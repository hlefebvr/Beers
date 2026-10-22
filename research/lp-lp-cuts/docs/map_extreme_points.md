# Extreme-point limitations and a one-hinge extension

These are exact constructions and proofs, with a numerical reproduction in
`experiments/search_map_counterexample.py`. They concern the unrestricted affine
response-map family over a fixed bounded relaxation; coefficient limits are not
responsible for the failures.

## Affine maps can fail at suboptimal HPR vertices

Write the selected point as \(z=(x,y)\). A feasible affine response map
\(T(z)=Kz+k\) must satisfy the original follower constraints at the same leader
decision for every \(z\in P\). Its cut is
\(d^\top y\le d^\top T(z)\).

**Singleton-fiber obstruction.** Suppose \(P\) contains points
\(z^j=(x^j,y^j)\) whose affine span is the affine hull of \(P\), and the original
follower has exactly the singleton feasible set \(\{y^j\}\) at \(x^j\). Every
feasible affine response map must satisfy \(T(z^j)=y^j\). Hence the affine map
\(T(z)-y\) vanishes on the affine hull of \(P\): the only response map is the
identity there. Every generated map cut is then the tautology \(0\le0\), even
if other vertices of \(P\) are bilevel infeasible.

The singleton condition is on original follower feasibility, not merely on the
selected-response fiber of an upper-constrained relaxation.

### A two-leader, one-follower example

Let \(x\in[0,1]^2\). The follower minimizes the scalar \(y\) subject to

\[
\begin{aligned}
 y&\ge0, & y&\ge x_1+x_2-1,\\
 y&\le4x_1, & y&\le4x_2,\\
 y&\le3-3x_1+x_2, & y&\le3+x_1-3x_2.
\end{aligned}
\]

The joint polytope is exactly

\[
 P=\operatorname{conv}\{(0,0,0),(1,0,0),(0,1,0),(1,1,1),
                       (1/2,1/2,2)\}.
\]

The first four points have singleton follower fibers and are affinely
independent in \(\mathbb R^3\). Explicitly, writing
\(T=a_1x_1+a_2x_2+by+c\), the first point forces \(c=0\), the next two force
\(a_1=a_2=0\), and the fourth forces \(b=1\).

The last point is an extreme point and is uniquely optimal for the HPR leader
objective \(\min -y\). At its leader decision, the follower optimum is zero;
the point \((1/2,1/2,0)\) is the midpoint of \((1,0,0)\) and \((0,1,0)\).
Its follower gap is therefore exactly 2, but its maximum affine-map cut
violation is zero.

This example does *not* defeat leader-only value envelopes: the corner values
are \(0,0,0,1\), whose concave envelope is \(\min(x_1,x_2)\). The cuts
\(y\le x_1\) and \(y\le x_2\) separate the apex by \(3/2\). Combined with the
joint-map strictness witness in `literature.md`, this establishes that joint
affine response-map cuts and leader-only vertex-envelope cuts are generally
incomparable.

### A three-leader, two-follower example defeating both families

Take \(x\in[0,1]^3\), follower \(y=(t,w)\), and objective \(\min t\). Define
the original follower graph by the polytope

\[
 P=\operatorname{conv}\left(
 \{(x_1,x_2,x_3,x_1x_2,x_2x_3):x\in\{0,1\}^3\}
 \cup\{(1/2,1/2,1/2,1/4,2)\}\right).
\]

Products occur only in this finite vertex specification; the actual instance
has purely linear constraints. An exact integer H-representation is given
below. Every cube-corner \(x\) has a singleton follower fiber: a convex
combination producing an extreme point of the projected cube can use only
vertices projecting to that same point. The corner values of
\([1,x_1,x_2,x_3,t,w]\) have rank 6. An elementary argument uses the corners
\(000,100,010,001,110,011\): the origin and three unit corners fix the affine
intercept and leader coefficients of \(T\) to zero, and the last two fix the
two follower columns to the identity. Hence every affine map is the identity.

Let \(v=(1/2,1/2,1/2,1/4,2)\). It is a vertex and is the unique maximizer of
\(w\), since all other vertices have \(w\le1\). The two corner points
\((0,1,0,0,0)\) and \((1,0,1,0,0)\) average to
\((1/2,1/2,1/2,0,0)\). The original follower value at the center is zero, so
the apex gap is exactly \(1/4\).

The concave envelope of the eight corner follower values \(x_1x_2\) is
\(\min(x_1,x_2)\), independently of \(x_3\). Every generator of \(P\) satisfies
\(t\le x_1\) and \(t\le x_2\), including the apex, so every point of \(P\)
already satisfies the entire family of leader-only affine value-majorant cuts
for the cube. Therefore **iterating affine maps and root-box vertex envelopes
over this fixed relaxation cannot change it at all**. This is a completeness
limitation at an HPR extreme point with bounded complete recourse, no upper
coupling constraints, and rational linear input.

For completeness, rows in this table mean
\(a_1x_1+a_2x_2+a_3x_3+a_t t+a_w w+c\le0\). Put every row in the original
follower, with \(x\) held fixed, and impose the leader cube bounds separately.

| \(a_1\) | \(a_2\) | \(a_3\) | \(a_t\) | \(a_w\) | \(c\) |
|---:|---:|---:|---:|---:|---:|
| -6 | -1 | 0 | 6 | 1 | 0 |
| -6 | 0 | -1 | 6 | 1 | 0 |
| -1 | 0 | 0 | 1 | 0 | 0 |
| 0 | -7 | 0 | 6 | 1 | 0 |
| 0 | -6 | -1 | 6 | 1 | 0 |
| 0 | -1 | 0 | -6 | 1 | 0 |
| 0 | -1 | 0 | 1 | 0 | 0 |
| 0 | -1 | 3 | 0 | 1 | -3 |
| 0 | 0 | -4 | 0 | 1 | 0 |
| 0 | 0 | -1 | -6 | 1 | 0 |
| 0 | 0 | 0 | -1 | 0 | 0 |
| 0 | 0 | 0 | 0 | -1 | 0 |
| 0 | 1 | 1 | 0 | -1 | -1 |
| 1 | 1 | 0 | -1 | 0 | -1 |
| 6 | 5 | 0 | -6 | 1 | -6 |
| 6 | 6 | -1 | -6 | 1 | -6 |

These facets were reconstructed from Qhull as integers and checked using exact
rational arithmetic for containment and zero residuals; their active point
sets also have the requisite facet rank. The reproduction reconstructs them
from the exact vertex specification rather than trusting a hand-entered matrix.

## A positive result on simplices

If \(P\) is a simplex, choose an original follower optimizer at each vertex
and interpolate these responses in its affine barycentric coordinates. Linear
follower feasibility is preserved by convex combinations. Thus at every
suboptimal simplex vertex a feasible affine map attains the true follower
optimum, and its maximum cut violation equals that vertex's full follower gap.
More generally, this holds for a vertex that is the apex of a pyramid: keep
the identity at all vertices of the opposite face and replace the apex's
response by an optimizer. The affine interpolation is then well defined.

## A one-hinge family restores existential vertex separation

Consider a fixed affine split \(q(z)=a^\top z+\beta\), and maps

\[
 T(z)=Kz+k+r\max(0,q(z)),\qquad d^\top r\le0,
\]

whose two affine pieces are certified follower feasible on
\(P_- =P\cap\{q\le0\}\) and \(P_+=P\cap\{q\ge0\}\), respectively. Each
cell admits its own Farkas multipliers. For fixed \(q\), searching over
\(K,k,r\) and the multipliers is an LP. The follower cost of this map is the
concave piecewise-affine function

\[
 d^\top T(z)=\min\{d^\top(Kz+k),
                     d^\top(Kz+k+r q(z))\}.
\]

Consequently *both* affine inequalities

\[
 d^\top y\le d^\top(Kz+k),\qquad
 d^\top y\le d^\top(Kz+k+r q(z))
\]

are globally valid over \(P\), despite each response branch being certified
only on its own cell. The cost-sign condition is essential to this argument.

**Vertex-separation theorem (existential split selection).** Every suboptimal
vertex \(v=(x_v,y_v)\) of a bounded follower-feasible \(P\) is separated by a
one-hinge map with strictly negative \(d^\top r\).

*Proof.* Expose \(v\) uniquely by a linear objective and choose an affine split
\(q\) with \(q(v)=1\) and \(q(w)<0\) at all other vertices \(w\) of \(P\).
Let \(u^*\) be an original follower optimizer at \(x_v\), and put
\(r=u^*-y_v\). Choose the base map to be the identity:

\[
 T(z)=y+r\max(0,q(z)).
\]

It is the identity on \(P_-\). Every vertex of \(P_+\) is either \(v\) or a
point on the split plane: no other original vertex lies strictly on its
positive side. On the split plane its image is the original feasible response;
at \(v\) the image is \(u^*\). Convexity and affine behavior on \(P_+\) prove
follower feasibility throughout that cell. Finally,
\(d^\top r=\phi(x_v)-d^\top y_v<0\), and the second map cut simplifies to
\(q(z)\le0\), which excludes \(v\). At \(v\), the map attains the full
follower gap. \(\square\)

This is an existence result, not a polynomial-time rule for finding a strong
split without enumerating vertices. An arbitrary fixed split need not isolate
the current vertex. It also does not imply finite convergence of a cutting
plane algorithm without branching.

For the combined counterexample above, take \(q=w-1\) and
\(r=(-1/4,-2)\). All cube-corner vertices have \(q\le0\), while \(q(v)=1\).
The response is

\[
 T_t=t-\tfrac14\max(0,w-1),\qquad
 T_w=w-2\max(0,w-1).
\]

It maps the apex to the feasible center response \((0,0)\), leaves the other
original vertices unchanged, and yields the globally valid cut \(w\le1\).
This cuts the previously immovable apex by 1.

### Prior-art boundary for the positive theorem

The underlying vertex-cap separation is part of classical reverse-convex and
intersection-cut geometry, not a justified novelty claim. In particular,
Towle and Luedtke, “Intersection Disjunctions for Reverse Convex Sets,”
Mathematics of Operations Research 47 (2022), 297–319, explicitly identify the
continuous bilevel-free convex set \(\{(x,y):d^\top y>\phi(x)\}\) and review
intersection cuts for it. The one-hinge proof above gives an explicit feasible
response-map realization of an isolating vertex-cap cut. A potential research
contribution would need to concern the restricted split synthesis LP, its
multiple affine consequences, split selection, or demonstrated computational
advantages over those established constructions.
[Primary full text](https://optimization-online.org/wp-content/uploads/2019/01/7018.pdf),
[DOI](https://doi.org/10.1287/moor.2021.1132).

## Reproduction

```sh
python3 experiments/search_map_counterexample.py
```

The script verifies exact rational facet containment, facet ranks, that all
listed generators are vertices, positive original follower gaps, and maximum
affine-map violations at most \(10^{-7}\). On the checked run, both maximum
map violations were exactly 0; certificate residuals were below \(10^{-15}\).
The scalar example's envelope violation was 1.5; the combined example's was
-0.25. Use `--output PATH` to save complete machine-readable instances and
the numerical certificate summary.
