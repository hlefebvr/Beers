# Radial-policy cutoff disjunction: an untested next cut family

This is a standard multi-term disjunctive-cut construction using the radial
feasible follower policy. It is a proposal, not a measured positive result.
It needs a valid incumbent objective upper bound `U` and is valid for all
solutions with objective at most `U`, rather than every worse feasible point.
As the incumbent improves, a cut made at an earlier larger `U` remains valid.

Let `a=1-x`, `D={a in [0,1]:Wa>=c}`, `c=W*1-A`, and use the radial policy
from `radial_policy_bound.md`. Since the true follower value dominates

```
R(a)=min( p'a, min_s b_s*p'a/(F_s*a) ),
```

a solution of objective at most `U` necessarily satisfies the disjunction

```
p'a <= U
OR (b_0*p-U*F_0)'a <= 0
OR ...
OR (b_{k-1}*p-U*F_{k-1})'a <= 0.
```

Equivalently, the open convex polyhedron where every displayed inequality
is strictly violated contains no competitive bilevel point. A node LP point
inside it is a candidate for a multi-term disjunctive cut. It need not lie
outside the convex hull of all disjuncts, so violation alone does not prove
that a separating linear cut exists.

Write `D={a:Ma<=d}`, including box bounds. For each disjunct `s` write its
extra halfspace as `g_s'a<=h_s`. Seek a common inequality `gamma'a>=delta`.
For nonnegative multipliers `mu_s,tau_s`, the conditions

```
gamma+M'*mu_s+g_s*tau_s = 0,
delta+d'*mu_s+h_s*tau_s <= 0
```

make it valid for that disjunct. Maximize `delta-gamma'abar` with one copy
for every disjunct and normalization `sum_s(1'*mu_s+tau_s)<=1`. The zero
cut is feasible. A positive optimum indicates a separating cut. For a
100-item, 15-resource model this has about 3500 nonnegative multiplier
variables and 1600 linking equations; the matrix is sparse. A bounded
root cut loop could be much cheaper than covering a 15-dimensional price
space, but that is only a hypothesis.

## Residual-safe coefficient certificate

An approximate CGLP need not satisfy the equalities. Choose any finite
common `gamma`, clamp every multiplier nonnegative, and define

```
e_s = gamma+M'*mu_s+g_s*tau_s,
delta_s = -d'*mu_s-h_s*tau_s+sum_i min(0,e_si),
delta = min_s delta_s.
```

Then `gamma'a>=delta` is still valid on the union, because each residual
is minimized over `a in [0,1]`. Native code must compute every expression
outward; LP objective and equality residuals are never certificates.
All disjuncts must be covered. In original leader columns the row becomes
`-gamma'x>=delta-sum_i gamma_i`, with usual omitted-coefficient compensation.

When constructing a floating resource disjunct, round each coefficient
`b_s*p_i-U*F_si` downward. Since `a>=0`, this enlarges the branch halfspace
and safely weakens the disjunction. Compute `c` downward for the same reason.
Prefer a guarded feasible upper value or a certified main incumbent; an
approximate unguarded objective must not create an objective cutoff.
No follower row or price region is silently dropped.

## Preconditions and next diagnostic

Use the same strict zero-sum packing detector, genuine boxes/gates, positive
resources, and a valid finite `U`. First record radial-policy violation at
ordinary/compact root points. Then solve a few CGLPs and replay the multiplier
certificate over every disjunct. If the root points lie in the convex hull
of the disjunction, abandon this separator or use node points; do not infer
value from the radial bound alone. Any native delivery must explicitly
support incumbent-dependent optimality cuts and the current node/global
scope. This note makes no novelty or runtime claim.

## Compact-root diagnostic (not native performance)

A single-threaded research prototype tested all five fifteen-resource
models and the hard five-resource OR10x500-0.50_10.dat-50 model. It used
recorded native guarded feasible upper values, coefficient-downward
branch construction, and exact Fraction residual certification for every
CGLP cut. It added the separately certified radial constant floor to the
compact LP before separation. The 6-case screen took 8.939 seconds.

| Instance | Initial policy value at root | Upper U | Accepted cuts | Radial floor | Final compact closure |
|---|---:|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 30975.412071 | 26734.761527 | 1 | 23670.896233 | 23670.896233 |
| OR30x100-0.50_5.dat-50 | 29286.696546 | 27393.436958 | 2 | 24048.245756 | 24048.245756 |
| OR30x100-0.50_6.dat-50 | 31156.245255 | 26443.002066 | 1 | 22991.093323 | 22991.093323 |
| OR30x100-0.50_7.dat-50 | 29635.904469 | 27127.102853 | 1 | 23376.249168 | 23376.249168 |
| OR30x100-0.50_9.dat-50 | 30020.175425 | 27632.576909 | 1 | 23555.517826 | 23555.517826 |
| OR10x500-0.50_10.dat-50 | 155326.108155 | 142533.713019 | 5 | 126504.603996 | 126504.603996 |

All six initial compact root points violate the radial cutoff. The
fifteen-resource models accept one or two cuts; the hard five-resource
case accepts the five-round cap. All eleven accepted cuts replay exactly
over all 126 disjunct terms with zero optimization calls. However none
raises the compact LP objective beyond the radial constant floor. Thus
these cuts change leader geometry but have no established additional bound
or native runtime value. Actual main KKT root points can differ, so this
compact-only result is not a complete separator verdict.

[Prototype](../scripts/prototype_radial_cglp.py),
[diagnostics and exact certificates](../results/radial_policy/cglp_screen.json),
and [no-LP replay](../scripts/replay_radial_cglp.py).

## Actual main KKT root-point screen

A separate observer captured all five fifteen-resource instances, radial
constant row off/on, at the first public root heuristic slot `kRoot/kFirst`.
It submitted no candidate and called no follower services. These are actual
main KKT LP points after SD setup, not a claim about the closure of every
later complementarity separation round. Item order was mapped by original
leader names through the raw unit gates; no naming convention was assumed.

The CGLP separated all ten points, with exact repaired violations shown
below using the CGLP normalization `||gamma||_1<=1`. Final rational
coefficient rounding changes that diagnostic norm by at most 5e-12;
normalization is not needed for cut validity. This screen took 5.974 seconds. All ten cuts
replayed exactly across their 160 disjunct terms with no LP solves. The
simple fixed remaining-profit cover separated none of these points, so
the more general CGLP direction matters. No native runtime claim follows.

| Instance | Radial row | Observed root bound | Policy value at root | U | Repaired CGLP violation | Profit-cover violation |
|---|---|---:|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | off | 17855.595278 | 33311.915820 | 26734.761527 | 0.249516 | -13070.915505 |
| OR30x100-0.50_10.dat-50 | on | 23670.896235 | 33292.015606 | 26734.761527 | 0.277171 | -1440.702779 |
| OR30x100-0.50_5.dat-50 | off | 18429.944311 | 32811.277463 | 27393.436958 | 0.220530 | -13478.912536 |
| OR30x100-0.50_5.dat-50 | on | 24048.245756 | 33874.937794 | 27393.436958 | 0.266072 | -2242.335167 |
| OR30x100-0.50_6.dat-50 | off | 17625.838294 | 32442.888444 | 26443.002066 | 0.233696 | -13048.129861 |
| OR30x100-0.50_6.dat-50 | on | 22991.093323 | 33011.584999 | 26443.002066 | 0.275537 | -2317.790730 |
| OR30x100-0.50_7.dat-50 | off | 18018.544733 | 32560.592179 | 27127.102853 | 0.197886 | -13553.870276 |
| OR30x100-0.50_7.dat-50 | on | 23376.249173 | 34067.676036 | 27127.102853 | 0.255071 | -2838.875078 |
| OR30x100-0.50_9.dat-50 | off | 18281.965657 | 32858.434867 | 27632.576909 | 0.195882 | -14500.271239 |
| OR30x100-0.50_9.dat-50 | on | 23555.517826 | 33627.358172 | 27632.576909 | 0.253787 | -3952.899119 |

[Named root observer artifact](../results/radial_cutoff/main-root-leaders.json),
[screen prototype](../scripts/prototype_radial_cglp_mainroot.py), and
[full exact cut coefficients/certificates](../results/radial_policy/cglp_mainroot_screen.json).
The next implementation question is safe native access to an appropriate
root point and incumbent-dependent global cut delivery. A cut generated
at another feasible structural seed remains valid, but its separation and
runtime value on the main root must be measured.

A further joint-disjunctive LP screen solved the full compact price LP
separately in every cutoff disjunct, rather than merely projecting the
leader union. All 86 branch LPs across the six targets completed in
0.758 seconds, and the minimum remains the radial floor on every target.
No extra constant bound is established by this stronger closure. These
are floating strength diagnostics, with no repaired infeasibility or
objective certificates. [Prototype](../scripts/prototype_radial_joint.py)
and [diagnostics](../results/radial_policy/joint_disjunctive_screen.json).

## Bounded native experiment

`highs/bilevel/core/radial_cglp_cuts.{h,cpp}` implements the general direction
under default-off `HBS_RADIAL_CGLP_CUTS`. This implementation is a testable
experiment; the prototype's separation result is not a native timing claim.
KKT refuses MIP-LP before preparation. Direct delivery checks current target
leader types, rather than the original raw binary declarations, because the
internally repaired continuous leader provides a valid upper bound only in
the LP-LP domain. The seed is a compact price search with zero splits,
at most two seconds, 100 LP solves and 100000 simplex iterations. Its
certified lower bound is ignored; the guarded feasible upper is required.

For each of at most three rounds, a continuous unannotated clone first
provides an optional point. When the calling scheduler is single threaded,
an additional annotated clone attempts to capture `kFirstRootLp` through
`HighsMipHeuristicHook`. It retains the bilevel/SD annotation, disables
native heuristics, permits one node and has a separate wall cap of at most
0.25 seconds. The callback only copies original-coordinate values; it
injects nothing and does not use `user_interrupt`, which does not stop this
hook's root processing. An actual captured point takes precedence. Logs
state `annotated-root-probe` or `lp-clone` and count captures, so an LP-clone
point is never presented as an observed main KKT root. Both probes and the
CGLPs share a hard ten-second ceiling inside the user's remaining deadline.

The CGLP uses positive/negative common-coefficient variables normalized by
their total at most one. Every disjunct gets nonnegative packing, upper-box,
lower-box and radial multipliers. The normalization only selects a useful
direction; it is not part of the validity certificate. Stored candidate
multipliers are clamped nonnegative and every term is repaired independently:

```
e_i = gamma_i - sum_j W_ji*mu_j + up_i - low_i + g_i*tau,
delta_s = c'*mu - sum_i up_i - h*tau + sum_i min(0,e_i).
```

All arithmetic relevant to validity is outward, including coefficient
construction and final conversion to original leader columns. The intended
full matrix is used even if the LP solver drops small coefficients. A
failed, nonfinite or interrupted term certificate invalidates the candidate
row; no subset of disjuncts is delivered. Solving to optimality is unnecessary
for validity, because arbitrary finite candidate multipliers suffice after
residual repair. Delivery requires a repaired separation margin above
`1e-7` and compensates signed coefficients omitted by the solver's small
matrix threshold using genuine original leader boxes. Target types and
complementarity metadata are retained, and neither an objective upper row
nor a primal candidate is injected. Hard limits of 250 items, 32 follower
resources, 64 leader budgets and 20000 CGLP columns bound model size.
