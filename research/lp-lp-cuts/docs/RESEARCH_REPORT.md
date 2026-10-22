# LP–LP cutting planes from certified follower responses

The most promising candidate developed in this investigation is a family of
**response-policy cuts**: construct a follower-feasible alternative as a
function of the current leader–follower point, and compare its cost with the
selected follower cost. Affine, hinge, and partitioned policies give LP
separators. They work at the root or over a restricted node domain and require
no follower multiplier bounds. The formulation is a candidate LP–LP
specialization; publication novelty has not been established.

The deliverables are executable separators, proofs, exact separating and
failure examples, an exhaustive small-instance validity oracle, root/local
experiments, and an integration review of the actual HiGHS-Bilevel source.
Native solver behavior is unchanged.

## 1. Candidate cut and its LP certificate

Use the minimizing follower convention

\[
 \phi(x)=\min\{d^\top u:Bu\ge b-Ax\},\qquad z=(x,y),\quad P=\{z:Gz\le h\}.
\]

`P` is the current outer relaxation of selected coordinates, including original
follower feasibility. Its domain must contain every bilevel point for which the
cut will be used. Genuine follower bounds are encoded as follower rows.

If an affine response \(T(z)=Kz+k\) satisfies
\(BT(z)\ge b-Ax\) for every \(z\in P\), follower optimality implies

\[
 \boxed{(d^\top E_y-d^\top K)z\le d^\top k.}\tag{1}
\]

For nonempty `P`, rowwise LP duality gives an exact certificate:

\[
 \Lambda\ge0,\qquad
 \Lambda G=-BK-AE_x,\qquad \Lambda h\le Bk-b.\tag{2}
\]

Minimizing \(d^\top(K\bar z+k)\) subject to (2) maximizes violation of (1)
at the candidate. The identity response is a feasible fallback, and the true
follower value bounds the separation objective below. The full map has
\(n_y(n_x+n_y+1)\) free response coefficients and \(m_fm_P\) nonnegative
certificate multipliers, before optional restrictions.

This is different from comparing a selected point with a constant follower
solution, and from requiring \(T\) to depend only on `x`. Its output can have
follower coefficients in directions other than `d`.

Leader constraints may mathematically restrict the **outer selected-coordinate
domain** `P`; they are never imposed on the alternative response. The native
solver's current regime rule broadly forbids leader rows in follower
certificates. An implementation needs the explicit distinction described in
[the integration review](solver_integration.md), rather than silently changing
that contract.

## 2. A rational root example beyond every x-only value cut

Let \(x\in[0,1]\), follower variables \((u,v)\), and follower objective
\(\min u\), with

\[
 u\ge x,\qquad u\ge1-x,\qquad 0\le v\le1.
\]

The leader also requires \(u\le1,\ v\le x,\ 2v\le u\), and minimizes
\(x/4-v\). The follower value is \(\max(x,1-x)\). Its concave envelope on
the leader interval is the constant 1, so **every affine value-majorant cut
in `x` alone is already implied by \(u\le1\)**.

The response

\[
 T_u=u-v+\frac{1+x}{4},\qquad T_v=0
\]

is follower feasible throughout the high-point relaxation. Exact certificates
are

\[
\begin{aligned}
 T_u-x&=\tfrac12(u-2v)+\tfrac12(u-x)+\tfrac14(1-x)\ge0,\\
 T_u-(1-x)&=\tfrac34(u+x-1)+\tfrac12(x-v)+\tfrac14(u-2v)\ge0.
\end{aligned}
\]

Its cut is

\[
 \boxed{v\le(1+x)/4.}\tag{3}
\]

The HPR optimum is \((x,u,v)=(1/2,1,1/2)\), with objective \(-3/8\).
Cut (3) raises the bound to \(-1/4\), the bilevel optimum. Equality is
attained, for example, at \((x,u,v)=(1/3,2/3,1/3)\).

![Joint response cut on the rational example](../results/figures/rational_example.png)

## 3. Stronger policies and precise limitations

Single affine maps are **not complete**, even at HPR extreme points. The
[exact counterexample document](map_extreme_points.md) constructs singleton
follower fibers at affinely spanning box corners. Those fibers force every
feasible affine map to be the identity. A suboptimal additional HPR vertex is
then immovable. A second example defeats affine maps and all root-box value
envelopes simultaneously. Thus combining those two simple families does not
solve the general separation problem.

Two extensions avoid that obstruction:

* **Concave-cost hinge responses.** Fix \(\ell(z)=a^\top z+\gamma\) and use
  \(T(z)=Kz+k+r\max(0,\ell(z))\). Certify feasibility on both split cells
  and require \(d^\top r\le0\). Then \(d^\top T\) is the minimum of two
  affine functions, and **both affine cost extensions give valid linear
  cuts**. For a bounded `P`, a suitable isolating split exists for every
  suboptimal vertex. This is an existence result; the tested split menu is
  heuristic and does not have that guarantee.
* **Partitioned policies with a shared affine cap.** Cover `P` with cells
  \(P_c\). Choose independent affine feasible responses \(T_c\), and one
  affine \(q(z)\), with \(d^\top T_c(z)\le q(z)\) on each cell. Both
  feasibility and cap inequalities have Farkas certificates, so minimizing
  \(q(\bar z)\) is an LP. The cut is \(d^\top y\le q(z)\). No continuity
  or hinge cost-sign condition is needed. For the same two-cell partition
  and unrestricted coefficients, this contains the hinge construction.

On a simplex, affine response interpolation at its vertices is exact. On a
simplicial cover, partitioned responses recover the joint value-envelope
cut family. The resulting closure is the exact bilevel convex hull when `P`
is bounded and follower optima are finite: the gap
\(g(z)=d^\top y-\phi(x)\) is nonnegative and concave on `P`, so a zero-gap
point can use only zero-gap vertices in a convex decomposition. This gives a
useful exponential reference hierarchy, rather than a scalable exact method.

The hinge and partition constructions separate the supplied failure examples;
they do not establish that a finite heuristic split menu is complete.

## 4. A smaller separator for an established disjunction

For any improving direction `r`, \(d^\top r<0\), put
\(I=\{i:B_i r<0\}\), \(k_i=-B_i r\), and
\(s_i(z)=A_ix+B_iy-b_i\). At every optimal follower response, at least one
blocking slack is zero. This disjunction is established improving-direction /
intersection-cut geometry, not a novelty claim.

Search for one affine \(q(z)=a^\top z+\beta\) satisfying

\[
 k_iq(z)\le s_i(z)\quad(z\in P,\ i\in I).\tag{4}
\]

The positive-part response \(y+r\max(0,q(z))\) is follower feasible, so
\(\boxed{q(z)\le0}\) is valid. Conditions (4) have a compact Farkas LP
with only \(n_x+n_y+1\) free output coefficients and one multiplier block per
blocker. On a bounded original-coordinate polytope it has the same separating
power, up to positive scaling, as the fixed blocker disjunctive hull. With
\(r=y^*(\bar x)-\bar y\), it separates every suboptimal original HPR vertex
in exact arithmetic. Lifted vertices projecting to interior points are not
covered by that statement.

This may be a useful implementation of a known disjunction, particularly for
small blocker supports. The prototype rejects nearly tangent directions when
roundoff can be amplified by \(1/k_i\). It retains **every negative blocker**;
dropping a tiny blocker was shown to create an order-one invalid cut.

## 5. Computational evidence

The saved experiments compare HPR, bounded-pair KKT triangles, and McCormick
aggregate strong duality with the candidate cuts. Dual caps in the baselines
come from exhaustive dual-vertex enumeration: they preserve an existential
optimal dual selection and do not claim to bound every optimal dual ray.
The cut generators themselves do not need that enumeration.

Every accepted cut is checked independently by maximizing its violation over
every enumerated dual-optimal follower face, intersected with leader rows and
the intended node box. The oracle optimizes whole tied faces, not just affine
primal bases. Analytic adversarial tests independently cover tiny binding rows,
nearly tangent directions, objective scaling, empty cells, and false tree-bound
and incumbent certificates. Tests inject an invalid cut and a failed baseline
LP to establish that the rejection/fallback mechanisms actually fire.

Completed numerical tables and failure counts are generated from the saved
JSON outputs. Partial `.progress.jsonl` files are restart checkpoints and are
not completed results. Tiny generated cases and the small spatial-tree harness
are diagnostics; their timings do not establish native HiGHS speedups.

Experiments restrict response/cap coefficients to 1000, use at most six
deterministic splits, and stop after eight cut rounds. Such restrictions can
change family containment. A second LP can select a smaller L1 output cut at
nearly optimal violation; this addresses degenerate certificates with large
coefficients, and is evaluated separately.

## 6. Prior art and next implementation decision

Audet–Haddad–Savard already derive disjunctive cuts for fully continuous linear
bilevel programming. Kleinert–Labbé–Plein–Schmidt provide directly relevant
primal–dual inequalities and McCormick strengthening. Towle–Luedtke explicitly
describe the continuous bilevel-free value-function geometry; improving
directions and adjustable affine/piecewise decision rules also have established
literature. The [literature review](literature.md) identifies primary sources
and limits the candidate contribution to response-policy synthesis over joint
relaxations, its local use, and any demonstrated strength or efficiency.

No exact prior use of the proposed joint-policy/shared-cap separator was found
in the targeted search. That is negative search evidence, not a novelty proof.

For native integration, start with one bounded root experiment using the
existing original-index root-cut plumbing, explicit refusals, and deterministic
work limits. Compare it with the current native cut stack before enabling
anything by default. Deep-node cuts can be targeted globally by certifying on
the global domain; truly local certificates require a proper subtree-scoped
sink. [The integration plan](solver_integration.md) gives the actual source
interfaces, sign conversions, index rules, existing equivalents, and tests.
