# Bounds for packing followers with several resources

This note records valid candidates for the remaining 22 LUNGO OR models.
It contains derivations and read-only raw-data counts, not new timing
evidence. The successful one-resource work does not justify dropping other
follower resources. The diagonal-policy, pair-exchange and aggregate-exchange
configurations already measured on OR5x100-0.25_5/7 were negative overall;
their isolated final-bound improvements are not evidence of runtime value.

An important existing internal implementation was identified during this
review: commit `bbd391e30`, `highs/bilevel/core/packing_price_search.cpp` and
`highs/bilevel/docs/packing_price_search.md`. It already implements resource
price boxes, McCormick relaxations, outward Lagrangian certificates, safe
interruption coverage, and spatial branching. Reuse as a bounded root
objective-cut generator is a different solver-delivery experiment, not a
new price-box method.

## Common formulation and certificate

Let the leader domain be

\[
X=\{x\in[0,1]^n:Wx\le A\},\qquad W\ge0,\ A\ge0,
\]

and the follower be

\[
\phi(x)=\max\{p^Ty:Fy\le b,\quad0\le y\le1-x\},
\qquad F\ge0,\quad b\ge0,\quad p>0.
\]

The leader minimizes \(c_0+\phi(x)\). Its genuine rows are leader-only;
there are no extra costs, couplings, or tighter follower bounds. Follower
duality gives

\[
\phi(x)=\min_{\lambda\ge0}H(x,\lambda),\quad
H(x,\lambda)=b^T\lambda+\sum_i g_i(\lambda)(1-x_i),\quad
g_i(\lambda)=(p_i-F_{\cdot i}^T\lambda)_+.
\]

For any finite nonnegative leader multiplier vector \(\mu\),

\[
D(\lambda,\mu)=b^T\lambda-A^T\mu+
\sum_i\min\{g_i(\lambda),(W^T\mu)_i\}
\]

is a lower bound on \(\min_{x\in X}H(x,\lambda)\). This follows from the
same box-compensated leader LP dual argument as the
[multiple-budget one-resource derivation](multibudget_critical_price.md).
An approximate LP may select multipliers, but validity comes from recomputing
this expression with nonnegative finite multipliers and conservative
arithmetic.

Restricting \(\lambda\) to sampled prices, axes, or one resource gives an
upper approximation to the follower value. Likewise, dropping follower
resource constraints relaxes its maximization and can increase the leader's
minimum. Neither shortcut alone produces a valid global lower-bound row.
Omitted prices or regions require their own lower certificates.

## Complete arrangement vertices

The hyperplanes

\[
\lambda_r=0\quad(r=1,\ldots,d),\qquad
F_{\cdot i}^T\lambda=p_i\quad(i=1,\ldots,n)
\]

partition the nonnegative price orthant into polyhedral cells. For fixed
\(x\), \(H\) is affine on each cell. Every cell is pointed because it is
contained in the nonnegative orthant. A finite linear minimum on a nonempty
pointed polyhedron has a vertex optimal solution. Thus a fixed leader point
has an optimal follower price at an arrangement vertex, even on a flat
optimal face. The same finite set works for all leader points.

Consequently one can enumerate all nonnegative vertices, solve the leader
gain LP at each, and take the minimum of certified bounds. For fixed
follower dimension \(d\), at most \(\binom{n+d}{d}\) hyperplane bases need
consideration before degeneracy and infeasibility filtering. This is
polynomial for fixed \(d\), but is impractical for the higher-resource OR
models.

For two resources, complete candidates are the origin, axis intercepts, and
nonnegative intersections of pairs of profit lines. For items \(i,j\), write

\[
\Delta=F_{1i}F_{2j}-F_{2i}F_{1j},\quad
N_1=p_iF_{2j}-F_{2i}p_j,\quad
N_2=F_{1i}p_j-p_iF_{1j}.
\]

When \(\Delta\ne0\), the intersection is
\((N_1/\Delta,N_2/\Delta)\). Retain it exactly when both coordinates are
nonnegative. Integer raw data permit exact signed determinants and
canonical common-denominator triples for duplicate removal. Near-parallel
floating-point lines cannot be discarded merely because a determinant is
small. A native interval implementation must prove nonexistence or enclose
every candidate; uncertainty must refuse, retain a conservative enclosure,
or fall back to region coverage.

The read-only integer audit found these exact distinct nonnegative vertices:

| Two-resource OR instance | Items | Leader budgets | Vertices |
|---|---:|---:|---:|
| OR5x250-0.25_2.dat-50 | 250 | 3 | 17073 |
| OR5x500-0.50_1.dat-50 | 500 | 3 | 65124 |
| OR5x500-0.50_10.dat-50 | 500 | 3 | 66760 |
| OR5x500-0.50_2.dat-50 | 500 | 3 | 64277 |
| OR5x500-0.50_3.dat-50 | 500 | 3 | 67530 |
| OR5x500-0.50_6.dat-50 | 500 | 3 | 68756 |
| OR5x500-0.50_7.dat-50 | 500 | 3 | 65912 |
| OR5x500-0.50_9.dat-50 | 500 | 3 | 67870 |

All eight have positive coefficients in both follower resource rows. Even
this two-dimensional case has many more candidates than the roughly 500
one-dimensional prices in the earlier extension.

An exact upper bound \(U\) permits screening: \(\mu=0\) certifies
\(D=b^T\lambda\), so a vertex with \(b^T\lambda\ge U\) needs no leader
LP. More generally, any previously obtained multiplier vector can supply a
cheap certificate. A repaired feasible leader point \(x\) and any
nonnegative price vector also give the upper bound
\(H(x,\lambda)\ge\phi(x)\ge\mathrm{OPT}-c_0\), without trusting an
approximate follower primal objective. Every screened vertex remains
covered by its certificate. Incomplete enumeration without such coverage
cannot yield a global bound.

## Price boxes: valid interruption and stronger relaxations

For positive follower weights, define
\(M_r=\max_i p_i/F_{ri}\). A coordinate above \(M_r\) can be clipped to
\(M_r\) without increasing \(H\): all cap-price terms are already zero,
and the resource-price term does not increase. More generally, zero
coefficients may be excluded from the maximum because their items are
unaffected by that coordinate; a zero resource row needs price zero.
Thus a finite box can preserve an optimum.

A certified upper bound \(U\), with \(b_r>0\), also permits
\(\lambda_r\le U/b_r\). Any omitted point has resource-price term at
least \(U\); retain that outside-region lower certificate when interpreting
the global bound. An unguarded heuristic primal objective must not supply
these caps.

For a covered box \([\ell,u]\), let
\(g^L_i=(p_i-F_{\cdot i}^Tu)_+\) and
\(g^U_i=(p_i-F_{\cdot i}^T\ell)_+\). A cheap box bound is

\[
b^T\ell-A^T\mu+
\sum_i\min\{g^L_i,(W^T\mu)_i\},\qquad\mu\ge0.
\]

A stronger box LP keeps prices live. Minimize
\(b^T\lambda+\sum_i z_i\) over \(x\in X\),
\(\lambda\in[\ell,u]\), and

\[
z_i\ge g^L_i(1-x_i),\qquad
z_i\ge p_i-F_{\cdot i}^T\lambda-g^U_i x_i.
\]

Every true product \(z_i=g_i(\lambda)(1-x_i)\) satisfies these rows.
They dominate the constant-corner bound and become exact at a singleton
price box. Finite bounds \(0\le z_i\le p_i\) are valid and permit generic
Lagrangian residual compensation.

This compact LP has the same optimal objective as the internal formulation
with explicit cap-price variables \(q_i\), availability variables
\(r_i=1-x_i\), product variables \(w_i=r_iq_i\), the dual rows
\(F^T\lambda+q\ge p\), and all four McCormick rows. For fixed \(x,\lambda\),
the minimizing cap price is canonical \(q_i=g_i(\lambda)\). The minimized
product relaxation is
\(\max\{g^L_i(1-x_i),q_i-g^U_i x_i\}\); McCormick upper rows do not
exclude that lower-envelope value. Substituting canonical \(q_i\) yields
exactly the two rows above. The compact form removes one variable and three
rows per item, but any runtime benefit must be measured.

For a direct safe dual of the compact LP, choose arbitrary
\(\alpha_i\in[0,1]\), \(\mu\ge0\), and define

\[
h_i=\alpha_i g^L_i+(1-\alpha_i)g^U_i,\quad
K=\sum_i[\alpha_i g^L_i+(1-\alpha_i)p_i],\quad
c_r=b_r-\sum_i(1-\alpha_i)F_{ri}.
\]

Convex-combining the two item lower planes, using the leader budgets, and
minimizing the remaining linear terms over finite boxes gives

\[
K-A^T\mu+\sum_i\min\{0,(W^T\mu)_i-h_i\}
+\sum_r\min\{c_r\ell_r,c_ru_r\}.
\]

This is valid for every such \(\alpha,\mu\); approximate LP duals may
select them. All coefficient sums and products still require outward
rounding. The existing generic repaired-Lagrangian implementation already
provides a broader certification mechanism, so this formula is an optional
compact implementation, not a new validity principle.

The minimum of valid bounds for a complete box frontier is a global lower
bound. Keep a parent's bound in coverage until both child boxes have valid
bounds. Preserve certificates for regions pruned at a tolerance. Therefore
a wall stop can return a valid partial-search lower bound, unlike an
incomplete vertex list. The existing internal search implements these
coverage rules with pending-parent and pruned-region bounds.

## A cheap inner-knapsack bound for any number of resources

For positive capacities, set

\[
v_i=\max_r F_{ri}/b_r.
\]

Then \(\sum_i v_i y_i\le1\) implies every original follower resource
constraint. The follower restricted to this inner knapsack has value
\(\psi(x)\le\phi(x)\). Consequently the already implemented one-resource
critical-price method gives

\[
\min_{x\in X}\psi(x)\le\min_{x\in X}\phi(x),
\]

and its constant objective-bound row is safe for the original model.
Weights must be rounded upward so the inner containment remains valid.
Direct reuse of the current positive-weight pricing routine also requires
\(v_i>0\) for every item; an item consuming no resource needs explicit
handling or refusal.
This may be weak, but it is cheap and avoids vector-price branching even
for the 4-, 5-, 15- and 29-resource cases. It differs from an ordinary
surrogate relaxation, which is unsafe here because the follower maximizes.
No performance claim follows from this derivation.

## Prior art and current contribution limits

The single-resource algorithms of
[Carvalho, Lodi and Marcotte (2018)](https://www.sciencedirect.com/science/article/abs/pii/S0167637717302870)
and [Fischer and Woeginger (2020)](https://www.sciencedirect.com/science/article/pii/S0167637720301450)
remain direct prior art. The full price arrangement and box derivations above
are straightforward consequences of LP duality, piecewise-affine geometry,
and McCormick convexification; no first-publication claim is established.

[Chen, Wu and Zhang (ICALP 2022)](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2022.39)
study several packing budgets at both levels and distinguish their binary
approximation setting from earlier continuous-knapsack algorithms. That
paper does not establish novelty for this continuous implementation.

More decisively, the repository's own commit `bbd391e30` already contains
the relevant vector-price spatial search and conservative lower certificate.
The proof review found its certificate valid in form: sign-compatible row
multipliers contribute their finite row bounds, then the interval residual
\(c-A^Tz\) is minimized over every finite column box. Returned LP dual
infeasibility is absorbed rather than ignored. Its pending-parent and
pruned-region accounting preserves coverage on interruption. A root-cut
port must retain original-data detection, ranged-follower-row refusal,
finite column bounds, arithmetic safeguards and complete frontier coverage.
Dropping one side of an original follower ranged row can invalidate the
bound. A bounded search whose lower certificate is inserted into the KKT
model may have different practical behavior from that existing standalone
search, but this delivery change needs a controlled native comparison.
