# Continuous follower cuts: derivations and research candidates

These are validity results and candidate algorithmic directions, not claims of
publication novelty. The most promising extension developed here is an affine
feasible follower response that depends on both the leader decision and the
current follower decision. It yields directions of cuts unavailable to ordinary
upper bounds on the follower value function, with a small exact example below.

## 1. Model and assumptions

Write the follower as

\[
\phi(x)=\min\{d^T w:Bw\ge b-Ax\},
\]

where follower variable bounds are included as rows of this system. The follower
variable is otherwise free. Let \(z=(x,y)\), and let \(E_xz=x\),
\(E_yz=y\). A nonempty polyhedron

\[
P=\{z:Gz\le h\}
\]

contains every bilevel-feasible point under consideration, and can contain
leader constraints, follower primal constraints, node bounds, and already valid
cuts. Only finite attained follower optima are relevant to the assertions below.
At a bilevel-feasible point,

\[
d^Ty=\phi(x).
\]

A comparison follower response needs to satisfy the follower's constraints. It
does **not** need to satisfy leader constraints, or local branching constraints
on the chosen follower response. Confusing these two requirements can discard
the true optimistic solution or make a separation procedure needlessly weak.

## 2. Joint affine feasible-response maps

**Proposition.** Suppose \(T(z)=Kz+k\) satisfies

\[
B(Kz+k)\ge b-AE_xz\qquad(z\in P).
\tag{2.1}
\]

Then the inequality

\[
(d^TE_y-d^TK)z\le d^Tk
\tag{2.2}
\]

is valid for all bilevel-feasible points in \(P\).

**Proof.** At such a point, \(T(z)\) is a feasible comparison response for the
same \(x\). Follower optimality gives \(d^TE_yz\le d^TT(z)\), which is
(2.2). No optimality or leader feasibility of \(T(z)\) is needed. This also
preserves every optimistic tie-breaking choice because the comparison uses only
the follower's primary objective. The proof is independent of the leader's
objective. The same necessary inequality holds for pessimistic feasible
responses, although it does not encode their tie-breaking rule. \(\square\)

An ordinary affine response policy \(T(x)=Wx+w\) is the restriction
\(K=[W\;0]\). Allowing the \(y\) block to be nonzero is consequential: the
resulting cut need not have its follower coefficients parallel to \(d\).

### 2.1 Compact LP separation through Farkas certificates

For a nonempty polyhedron \(P\), condition (2.1) is equivalent, row by row, to
existence of a nonnegative matrix \(\Lambda\) satisfying

\[
\Lambda G=-(BK+AE_x),\qquad
\Lambda h\le Bk-b,\qquad \Lambda\ge0.
\tag{2.3}
\]

Indeed, \(Gz\le h\) and (2.3) imply
\(-(BK+AE_x)z\le Bk-b\). Conversely, ordinary LP duality gives the
certificate for each valid affine inequality. No boundedness of \(P\) is
necessary for the equivalence. If equalities are represented separately, their
Farkas multipliers must be free; representing each equality by two inequalities
is also correct.

At a candidate \(\bar z\in P\), solve the LP

\[
\min_{K,k,\Lambda\ge0}\ d^T(K\bar z+k)
\quad\text{subject to (2.3).}
\tag{2.4}
\]

The identity map \(T(z)=E_yz\) is feasible whenever \(P\) includes follower
primal feasibility. Thus the separator always has a fallback map. Its objective
is bounded below by \(\phi(\bar x)\) if that follower problem has a finite
optimum. A strict improvement over \(d^T\bar y\) yields a violated cut. The
separation objective equals the cut violation with reversed sign, so it needs no
arbitrary coefficient normalization to be well-defined. Ill-conditioned optimal
coefficients can still justify a secondary norm-minimization or coefficient
bound, which restricts the searched family and must not be confused with a
validity requirement.

There are \(m(n+m+1)\) free map parameters and \(q p\) nonnegative
multipliers for \(m\) follower variables, \(n\) leader variables, \(q\)
follower rows, and \(p\) rows of \(P\). Optional sparsity masks on \(K\)
offer an implementation tradeoff. Root maps are globally valid; maps certified
over a node relaxation must remain local to that node and its descendants.

### 2.2 Exact rational example: strictly beyond all x-only affine cuts

Use one leader variable \(x\) and two follower variables \((u,v)\). The
follower solves

\[
\min u\quad\text{s.t.}\quad
u\ge x,\quad u\ge1-x,\quad v\ge0.
\]

An optional follower bound \(v\le1\) changes nothing below. The leader also
requires

\[
0\le x\le1,\quad u\le1,\quad v\le x,\quad 2v\le u.
\tag{2.5}
\]

The follower value is \(\phi(x)=\max(x,1-x)\). All leader values in
\([0,1]\) occur at bilevel-feasible points, by taking \(v=0\). Any affine
function of \(x\) that majorizes \(\phi\) must have value at least 1 at both
endpoints, and therefore at least 1 at \(x=1/2\). The strongest upper concave
envelope on this interval is the constant 1. Consequently the point

\[
\bar z=(\bar x,\bar u,\bar v)=(1/2,1,1/2)
\]

satisfies the relaxation and every x-only affine value upper-bound cut.

Now define the joint response

\[
T_u(x,u,v)=u-v+\frac{1+x}{4},\qquad T_v(x,u,v)=0.
\tag{2.6}
\]

It is follower feasible throughout \(P\). The exact certificates are

\[
T_u-x=
\tfrac12(u-2v)+\tfrac12(u-x)+\tfrac14(1-x)\ge0,
\]

\[
T_u-(1-x)=
\tfrac34(u+x-1)+\tfrac12(x-v)+\tfrac14(u-2v)\ge0.
\]

Also \(T_v=0\ge0\), and the optional bound \(T_v\le1\) holds. The response
map cut is

\[
v\le\frac{1+x}{4}.
\tag{2.7}
\]

At \(\bar z\), it cuts \(1/2\) down to \(3/8\). It is tight at the
bilevel-feasible points
\((x,u,v)=(1/3,2/3,1/3)\) and \((1,1,1/2)\). The strict-strength claim
concerns all globally valid affine upper bounds on the follower value that
depend only on \(x\), taken together with the original primal/leader
relaxation. It does not claim dominance over arbitrary KKT disjunctive cuts.

The mechanism is structural rather than numerical: the map uses upper-level
coupling constraints to limit how much the current follower component \(v\)
can coexist with an unnecessarily expensive \(u\). The comparison response
itself is free to set \(v\) to zero and violate the leader constraints.

### 2.3 Extension: lifted value envelopes over the joint polytope

If the vertices \(z^j=(x^j,y^j)\) of bounded \(P\) can be enumerated, solve
the follower at every \(x^j\). Every affine \(a^Tz+\beta\) satisfying

\[
a^Tz^j+\beta\ge\phi(x^j)\quad\text{for every vertex }j
\tag{2.8}
\]

majorizes \(\phi(E_xz)\) throughout \(P\), because the latter is convex.
Therefore

\[
d^TE_yz\le a^Tz+\beta
\tag{2.9}
\]

is valid. Minimizing \(a^T\bar z+\beta\) subject to (2.8) gives the strongest
member at \(\bar z\). Its dual is the concave envelope

\[
\max\{\sum_j\lambda_j\phi(x^j):
\sum_j\lambda_jz^j=\bar z,\ \sum_j\lambda_j=1,\ \lambda\ge0\}.
\]

Every affine-map objective \(d^TT(z)\) is such an affine majorant, so this
joint-vertex construction contains all affine-map cuts as a family. It can be
exponentially more expensive. An x-only vertex envelope discards the upper-level
coupling information encoded by the \(y\) coordinates of the joint vertices.

**Exact hull theorem.** If \(P\) is bounded and entirely follower-primal-feasible,
the intersection of \(P\) with **all** inequalities (2.9) is exactly the convex
hull of its bilevel-feasible points.

**Proof.** Define the nonnegative vertex gaps
\(g_j=d^Ty^j-\phi(x^j)\ge0\). Let \(\operatorname{cav}_P\phi\) denote the
vertex concave envelope above. For \(z\in P\),

\[
d^TE_yz-\operatorname{cav}_P\phi(z)
=\min\{\sum_j\lambda_jg_j:
\sum_j\lambda_jz^j=z,\ \sum_j\lambda_j=1,\ \lambda\ge0\}\ge0.
\]

Hence satisfying all envelope cuts is equivalent to admitting a convex
combination using only vertices with \(g_j=0\), namely bilevel-feasible
vertices. Conversely any bilevel-feasible point belongs to that same convex
hull: \(g(z)=d^TE_yz-\phi(E_xz)\) is concave and nonnegative on \(P\), so
\(0=g(z)\ge\sum_j\lambda_jg_j\ge0\) in any vertex decomposition. Thus
only zero-gap vertices can have positive weights in such a decomposition.
\(\square\)

The theorem requires all joint vertices and all envelope facets, rather than a
single facet separated at a point. It also requires the primal-feasibility
assumption for the nonnegative-gap argument. This provides an exact small-case
reference closure against which compact map cuts can be compared.

### 2.4 Affine-map cuts are incomplete on a fixed domain

The following counterexample separates the joint-vertex envelope family from
the compact affine-map family. Take \(x\in[-1,1]^2\), follower variables
\((w,t)\), and follower problem

\[
\min t\quad\text{s.t.}\quad t\ge0,
\]

\[
w\ge x_1+x_2-1-t,\qquad
w\ge-x_1-x_2-1-t,
\]

\[
w\le x_1-x_2+1+t,\qquad
w\le-x_1+x_2+1+t.
\tag{2.10}
\]

The leader adds \(t\le1\). The relaxation \(P\) is bounded. The interval
for \(w\) at \(t=0\) is

\[
|x_1+x_2|-1\le w\le1-|x_1-x_2|.
\]

It is nonempty throughout the square, since
\(|x_1+x_2|+|x_1-x_2|=2\max(|x_1|,|x_2|)\le2\). Therefore
\(\phi(x)=0\) everywhere and the exact hull satisfies \(t\le0\).

Consider \(\bar z=(x_1,x_2,w,t)=(0,0,0,1)\). For each of the four square
corners, \(z^j=(x^j,0,1)\) lies in \(P\). Let
\(\sigma_j=x^j_1x^j_2\), so the values in corner order
\((++),(+-),(-+),(--)\) are \((1,-1,-1,1)\). At each corner the follower
constraints on any response \((w',t')\) imply

\[
t'\ge|w'-\sigma_j|.
\]

For an arbitrary affine response map \(T\), write
\(a_j=T_w(z^j)\), \(q_j=T_t(z^j)\). Affineness on the square implies
\(\sum_j\sigma_ja_j=0\). Follower feasibility of the map implies

\[
\sum_jq_j\ge\sum_j|a_j-\sigma_j|
\ge\left|\sum_j\sigma_j(a_j-\sigma_j)\right|=4.
\]

Since \(\bar z\) is the average of the four inputs, affineness also gives
\(T_t(\bar z)=\frac14\sum_jq_j\ge1\). Consequently no affine-map cut
certified over this fixed \(P\) separates \(\bar z\), while the joint-vertex
closure cuts it by \(t\le0\).

This does not rule out improvement from several rounds of separation that
recertify maps over successively smaller relaxations: the four nonoptimal
corner inputs used as witnesses may disappear after other cuts are added.
It proves strict incompleteness of the entire map family certified over the
original fixed relaxation. It also explains why generic adjustable-robust
affine-policy limitations are relevant to this candidate.

### 2.5 A subset where one joint map is exact: simplicial domains

If the joint relaxation \(P\) is a simplex, let \(\lambda_j(z)\) be its
nonnegative affine barycentric coordinates. Pick an optimal follower response
\(w^j\) at the leader coordinate \(x^j\) of every vertex, and set

\[
T(z)=\sum_j\lambda_j(z)w^j.
\]

This is affine and follower feasible: convex combinations of the vertex
follower constraints give \(BT(z)\ge b-AE_xz\). Its objective is the vertex
interpolant \(\sum_j\lambda_j(z)\phi(x^j)\). The single map inequality forces
\(\sum_j\lambda_j(z)g_j\le0\). Since every term is nonnegative, it leaves
exactly the face generated by the bilevel-feasible simplex vertices. By the
exact hull theorem, that is the full convex hull of the bilevel-feasible part of
the simplex. Affine response maps are therefore ideal on simplicial domains,
even though they are incomplete on general polytopes. This is a mathematically
useful subset result; it does not imply that triangulating a large joint
relaxation is computationally attractive.

### 2.6 Continuous hinge response maps with concave objective

Fix a split \(\ell(z)=a^Tz+\beta\) and seek

\[
T(z)=Kz+k+r\max(0,\ell(z)).
\tag{2.11}
\]

Feasibility over \(P\) can be certified by separate Farkas systems for the
two nonempty cells \(P\cap\{\ell\le0\}\) and
\(P\cap\{\ell\ge0\}\). The affine responses on these cells are respectively
\(Kz+k\) and \((K+ra^T)z+k+r\beta\). They agree at the split, so the map is
continuous. Because \(a,\beta\) are fixed, these certificate constraints are
linear in the unknown \(K,k,r\).

Impose \(\kappa=d^Tr\le0\). Then the comparison objective is concave:

\[
d^TT(z)=L_0(z)+\kappa\max(0,\ell(z))
=\min\{L_0(z),L_0(z)+\kappa\ell(z)\},
\]

where \(L_0(z)=d^T(Kz+k)\). Both affine expressions individually majorize
\(d^TT(z)\) **on all of \(P\)**, not only on their construction cells.
Follower optimality therefore gives both globally valid linear cuts

\[
d^Ty\le L_0(z),\qquad
d^Ty\le L_0(z)+\kappa\ell(z).
\tag{2.12}
\]

The sign condition is essential for this direct global linear-cut argument.
Feasibility alone still gives a valid piecewise comparison inequality, but a
convex hinge objective cannot be replaced by both affine extensions globally.
Choosing \(r=0\) recovers all affine maps; the hinge family therefore contains
them.

For the XOR counterexample, take \(\ell=x_1+x_2\) and

\[
T_w=-x_1-x_2-1+2\max(0,x_1+x_2)=|x_1+x_2|-1,
\qquad T_t=0.
\]

This response uses the lower endpoint of the nonempty optimal interval, so it
is feasible on the entire square and has zero objective. Its hinge correction
is in the nullspace of the follower objective, \(d^Tr=0\). It gives the exact
cut \(t\le0\), strictly beating every fixed-domain affine response map at the
point proved above. Thus allowing piecewise corrections in objective-free
follower directions is already useful.

For \(k\) fixed hinges, use
\(T=Kz+k_0+\sum_{j=1}^k r_j\max(0,\ell_j(z))\), with
\(d^Tr_j\le0\). Robust feasibility can be checked on each nonempty sign
cell, and the objective is the minimum of \(2^k\) affine extensions. At a
candidate, its active hinge signs identify a strongest extension, so one may
add that cut without explicitly emitting all \(2^k\) cuts. Certification still
potentially needs \(2^k\) cells. A finite sum of shallow hinges does not
represent every continuous piecewise-affine map in dimension at least two;
no general completeness claim follows from allowing a few hinges.

Useful split candidates are leader critical-region boundaries, sums or
differences of follower RHS parameters, and hyperplanes where a sampled
follower response changes basis. Candidate splits can be tested independently
by LP, then ranked by achieved cut violation or bound improvement. Optimizing
the split coefficients jointly with \(r\) introduces bilinear terms and loses
the LP formulation.

### 2.7 Partitioned affine responses with a shared affine objective cap

A further LP extension avoids imposing concavity on a parameterized response.
Fix a finite polyhedral cover \(P=\bigcup_cP_c\). In each nonempty cell seek
an independent affine feasible response \(T_c(z)=K_cz+k_c\), together with
one common affine scalar cap \(q(z)=a^Tz+\beta\), satisfying

\[
BT_c(z)\ge b-AE_xz,\qquad d^TT_c(z)\le q(z)
\quad(z\in P_c).
\tag{2.13}
\]

Every bilevel-feasible point belongs to at least one cell and satisfies
\(d^Ty\le d^TT_c(z)\le q(z)\). Therefore the single global cut

\[
d^Ty\le a^Tz+\beta
\tag{2.14}
\]

is valid. Neither continuity across cell boundaries nor leader feasibility of
the responses is required. Multiple responses being defined at a boundary is
harmless because each is follower feasible there.

For \(P_c=\{z:G_cz\le h_c\}\), the feasibility rows use (2.3) with
\(G_c,h_c\). The objective-cap inequality has a nonnegative Farkas multiplier
\(\mu_c\) satisfying

\[
\mu_cG_c=d^TK_c-a^T,\qquad
\mu_ch_c\le\beta-d^Tk_c.
\]

Thus minimizing \(a^T\bar z+\beta\) subject to all certificates is an LP.
The family contains ordinary affine maps, by taking the same response in every
cell and its objective as the cap. It also contains the cuts from a concave
hinge objective: any one of its global affine extensions serves as the cap.
Independent cell policies can be more flexible than the tied coefficients of
a continuous hinge. A fixed split into two halfspaces provides a small first
extension; adaptive cell refinement provides a hierarchy.

**Exactness on a simplicial cover.** If bounded follower-primal-feasible
\(P\) is partitioned into simplices, the family (2.14) equals the full lifted
vertex-envelope family. To see this, start with any affine majorant
\(q\ge\phi(E_xz)\) on \(P\). At each simplex vertex choose an optimal follower
response and interpolate it using that simplex's affine barycentric
coordinates. This yields a feasible affine response on the cell with objective
at most \(q\), by interpolation of the vertex inequalities. Conversely (2.13)
directly implies \(q\ge\phi\) throughout \(P\). Hence the exact hull theorem
applies. The cover can have additional interior vertices; an affine majorant
of the original joint vertices already majorizes the convex function
\(\phi\) at those new vertices.

The number of cells can be exponential, so this is both an exact reference
method for small instances and a route to restricted split families for larger
ones. It is not a claim that an arbitrary coarse partition is exact.

## 3. Improving-direction blocker cuts

For a fixed vector \(r\) with \(d^Tr<0\), define

\[
I(r)=\{i:B_ir<0\},\qquad s_i(x,y)=B_iy-b_i+A_ix.
\]

**Proposition.** Every finite follower optimum has \(s_i=0\) for at least one
\(i\in I(r)\).

**Proof.** If every such slack is positive, choose
\(0<t\le\min_{i\in I(r)}s_i/(-B_ir)\). Then \(y+tr\) is follower
feasible and strictly improves the objective, a contradiction. If \(I(r)\) is
empty, \(r\) is an improving recession direction and there is no finite follower
optimum. \(\square\)

Thus a primal descent direction gives a valid active-row disjunction

\[
\bigvee_{i\in I(r)}s_i=0.
\tag{3.1}
\]

This is not novel at the level of improving-direction or intersection-cut
principles; see the prior-art notes below. It is useful because it avoids any
bound on follower dual multipliers.

### 3.1 Cheap bounded-slack inequality

Compute valid local upper bounds \(U_i\ge\max_{z\in P}s_i(z)>0\). Then

\[
\sum_{i\in I(r)}\frac{s_i(z)}{U_i}\le |I(r)|-1
\tag{3.2}
\]

is valid on the disjunction: one term is zero and each other term is at most 1.
It is the convex-hull inequality for the zero-coordinate disjunction over an
independent slack box. It can be weak when that box is a poor relaxation of the
actual slack image. An infinite \(U_i\) prevents use of this formula for that
blocker; omitting the blocker entirely is generally invalid. If some
\(U_i=0\), the corresponding disjunction is already satisfied throughout \(P\),
and this direction gives no additional information. A singleton blocker forces
its row to equality; a singleton with strictly positive minimum local slack
proves the node has no bilevel-feasible point.

If lower bounds prove certain blockers strictly inactive throughout \(P\),
their disjuncts can be discarded locally. If all disjuncts disappear, fathom the
node. These conclusions require certified bounds, not the signs of slacks at
one sampled solution.

### 3.2 Strong disjunctive separator

For a stronger cut use the disjunction over polyhedra

\[
P_i=P\cap\{s_i=0\},\qquad i\in I(r).
\]

A standard Balas cut-generating LP can separate from
\(\operatorname{conv}(\bigcup_iP_i)\). Equivalently, an extended convex-hull
formulation uses nonnegative weights \(\lambda_i\), copies \(z^i\), and

\[
z=\sum_i z^i,\quad \sum_i\lambda_i=1,\quad
Gz^i\le h\lambda_i,\quad
(B_iE_y+A_iE_x)z^i=b_i\lambda_i.
\]

Recession effects require the usual closed-hull care for unbounded polyhedra.
In a bounded node relaxation this formulation is straightforward. The resulting
cuts can exploit coupling between slack coordinates that (3.2) misses.

### 3.3 Direction selection

Cheap options include signed coordinate directions, an optimal follower
response minus the current response, and edge/circuit directions of the
follower matrix. For a prescribed blocker set \(S\), feasibility of

\[
d^Tr\le-1,\qquad B_ir\ge0\quad(i\notin S)
\]

tests whether an improving direction exists whose blockers lie inside \(S\).
Shrinking \(S\) gives smaller disjunctions, but the search is combinatorial.
Normalize the objective decrease to avoid the irrelevant scaling of \(r\).
An exact continuous-follower characterization is: a feasible \(y\) is optimal
if and only if every improving direction is blocked by an active row. This
follows directly from LP first-order optimality, but does not make a finite
separation scheme automatic.

### 3.4 Cheap affine-step maps for one improving direction

For a fixed improving direction \(r\), restrict the joint response map to

\[
T(z)=E_yz+r\ell(z),\qquad \ell(z)=a^Tz+\beta.
\]

Robust follower feasibility is equivalent to the following affine step bounds
over \(P\):

\[
\ell(z)\le s_i(z)/(-B_ir)\quad(B_ir<0),
\]

\[
\ell(z)\ge-s_i(z)/(B_ir)\quad(B_ir>0).
\]

Rows with \(B_ir=0\) are unchanged. These robust inequalities have Farkas
certificates and can be optimized by an LP maximizing \(\ell(\bar z)\).
The zero step is feasible. If the optimum is positive, the resulting cut is
\(\ell(z)\le0\), since \(d^Tr<0\). This uses only \(n+m+1\) map
parameters, compared with \(m(n+m+1)\) for the unrestricted map. It is a
computationally useful restriction, not a dominance claim over the full
direction disjunction.

The step need not be nonnegative away from the separated point. Negative steps
may worsen the follower objective, which is allowed for a feasible comparison
response. Imposing nonnegativity everywhere can destroy the construction: a
nonnegative affine step dominated by several independent blocker slacks must
vanish on their zero faces, and may therefore be identically zero.

### 3.5 Positive-part steps: a compact exact separator for one disjunction

A more flexible alternative to the signed affine step is

\[
T(z)=E_yz+r\max(0,q(z)),\qquad q(z)=a^Tz+\beta,
\tag{3.3}
\]

where \(d^Tr<0\) and the affine step predictor obeys

\[
q(z)\le\frac{s_i(z)}{-B_ir}\quad(z\in P,\ i\in I(r)).
\tag{3.4}
\]

Because follower primal feasibility makes the right sides nonnegative, (3.4)
also bounds \(\max(0,q)\). Every blocker row remains feasible; every nonblocker
row is unchanged or improves under the nonnegative step. Thus (3.3) is a
feasible response map. Its objective is
\(d^Ty+(d^Tr)\max(0,q)\), a concave hinge objective. The nontrivial linear
cut from its two extensions is simply

\[
q(z)\le0.
\tag{3.5}
\]

Synthesize \(q\) by maximizing \(q(\bar z)\) subject to the robust affine
inequalities (3.4), using one Farkas certificate per blocker. There are only
\(n+m+1\) step parameters, and no robust lower-step bounds or separate sign
cell certificates are required. The zero predictor is feasible. Validity also
follows directly from the blocker disjunction: an active blocker has \(s_i=0\),
which forces \(q\le0\). The positive-part response interpretation explains
why nonblocker rows need no additional restriction.

**Exact separating power for the fixed disjunction.** On bounded \(P\),
(3.4) can produce a violated cut at \(\bar z\) if and only if \(\bar z\)
lies outside \(\operatorname{conv}(\bigcup_{i\in I(r)}P_i)\), where
\(P_i=P\cap\{s_i=0\}\).

**Proof.** Every synthesized cut is valid on each \(P_i\), so one direction
is immediate. Conversely, suppose an affine function \(f\) separates the
point: \(f(\bar z)>0\), and \(f\le0\) on every \(P_i\). For every vertex
\(v\) of \(P\) with \(f(v)>0\), all blocker slacks satisfy \(s_i(v)>0\);
otherwise \(v\in P_i\) would contradict branch validity. Choose

\[
0<\alpha\le\min_{i,\,v:\,f(v)>0}
\frac{s_i(v)}{(-B_ir)f(v)}.
\]

This is a strictly positive minimum over finitely many positive quantities.
Set \(q=\alpha f\). At vertices where \(f\le0\), (3.4) holds because the
right side is nonnegative. At all other vertices it holds by the choice of
\(\alpha\). Affineness extends (3.4) to all of \(P\), while
\(q(\bar z)>0\). \(\square\)

Thus fixed reciprocal direction slopes provide a normalization of separating
cuts without losing their separating power on bounded domains. This is
closely related to a CGLP in which the branch multipliers are fixed and the
remaining multipliers are optimized; numerical conditioning and cut selection
can differ from a fully normalized CGLP.

In particular, every bilevel-infeasible vertex \(\bar z\) of bounded \(P\)
can be separated by this construction for a suitable improving direction.
Take \(r=y^*(\bar x)-\bar y\). Every blocker has strictly positive slack
at \(\bar z\), since the comparison response is feasible. An affine function
that is positive at the exposed vertex and negative at all other vertices can
be scaled as above to satisfy (3.4). This establishes vertex separation, not
finite convergence of iterative cutting planes or equality of a single round
of all direction cuts with the full bilevel hull.

When a numerical domain includes auxiliary variables but the predictor \(q\)
depends only on original \((x,y)\), the exact separation statement applies to
the projected disjunctive hull. A vertex of the full extended domain can
project to a nonvertex, so the original-space vertex-separation guarantee does
not automatically extend to every lifted vertex.

## 4. Ordinary upper-envelope and affine-policy cuts

The dual representation

\[
\phi(x)=\max\{\pi^T(b-Ax):B^T\pi=d,\ \pi\ge0\}
\]

shows convexity. A dual feasible point gives a lower bound on \(\phi\), which
cannot simply be placed on the right of \(d^Ty\le\phi(x)\): that reversal is
an invalid optimality cut. A follower-feasible affine response \(Wx+w\) gives
the correctly directed upper bound and cut \(d^Ty\le d^T(Wx+w)\).

Over \(X=\operatorname{conv}\{v^1,\ldots,v^N\}\), affine majorants of the
vertex values \(\phi(v^j)\) majorize \(\phi\) on all of \(X\). Solving the
small majorant LP at a candidate gives the concave-envelope value there.
Feasible, possibly suboptimal follower values at vertices remain safe upper
bounds; dual lower bounds do not. Missing vertices invalidate this construction
unless an independent majorization certificate covers the unsampled region.

On a simplex the vertex interpolant is the unique affine envelope and can be
realized by interpolating follower optimizers. On a box there can be several
facets; the strongest envelope generally requires more than one inequality.
Refining the box at a node can strengthen these cuts. If \(\phi\) is affine
throughout a node domain, a feasible optimal affine response is exact there.
Infeasible follower vertices require a separate feasibility treatment; assigning
them a finite objective value silently is unsafe.

### 4.1 Certified local exactness from a follower basis

Suppose \(J\) indexes \(m\) linearly independent follower rows, so \(B_J\)
is invertible. Define the basic affine response

\[
W=-B_J^{-1}A_J,\qquad w=B_J^{-1}b_J.
\]

If the constant dual vector supported on \(J\),

\[
\pi_J=B_J^{-T}d,\qquad \pi_{-J}=0,
\]

is nonnegative, it is dual feasible. If \(Wx+w\) is also follower feasible
throughout a node leader domain, complementary slackness proves it is optimal
throughout that domain. Thus \(\phi(x)=d^T(Wx+w)\) there, and the policy cut
enforces exact follower optimality at that node. Strict dual positivity is not
needed. The RHS parameterization makes the dual basis independent of \(x\).

For an axis-aligned box centered at \(x^0\), with radii \(r_j\), write

\[
c_i=B_iW+A_i,\qquad
s_i^0=B_i(Wx^0+w)-b_i+A_ix^0.
\]

The basis policy is valid over the box precisely when

\[
\sum_j|c_{ij}|r_j\le s_i^0\quad\text{for every follower row }i.
\tag{4.1}
\]

This is an exact robust box test and is cheap after a follower LP solve. For a
uniform infinity-norm radius, a sufficient and exact centered-box radius is

\[
\rho\le\min_{i:\|c_i\|_1>0}s_i^0/\|c_i\|_1.
\]

Basis rows have both \(c_i=0\) and \(s_i^0=0\). A degenerate nonbasis active
row with \(c_i\ne0\) can force the two-sided radius to zero; a one-sided node
may still fit the critical region. Testing linear row minima directly over the
actual node projection can certify larger regions than the enclosing box. A
node wholly inside one certified critical region needs no further follower
optimality branching. When several regions intersect the node, these tests can
also suggest a leader-space branch that isolates a region, although choosing a
good branch requires computation.

## 5. Computational tests suggested by the theory

1. Include the exact joint-map example as a strict regression test and compare
   its point against all x-only affine upper-envelope cuts.
2. Compare root joint-map separation to x-only robust policies, vertex-value
   envelopes, and valid KKT big-M/indicator relaxations where available.
3. Separate multiple rounds over the current strengthened \(P\): previous cuts
   can make a new affine response map feasible. Record every certificate's
   domain, because this iterative use is valid only when previous cuts are valid.
4. Test node domains separately, including follower-variable bounds imposed by
   branching. These bounds restrict the point \(z\), not the comparison response
   at fixed \(x\).
5. For blocker directions, distinguish the independent-slack-box inequality from
   the full disjunctive hull. Lack of violation of (3.2) says little about the
   strength of the underlying disjunction.
6. Validate a discovered map by independent row LPs over \(P\), and retain its
   exact Farkas certificate when possible. Random follower-optimum sampling is
   useful for finding implementation mistakes, but it is not a validity proof.

### 5.1 Numerical certificates need scaling-aware acceptance

The propositions above are exact-arithmetic statements. Floating-point
certificate residuals alone do not constitute exact validity certificates,
especially when rows or direction normalizers are small. An explicit failure
case is a scalar follower with rows \(10^{-10}y\ge0\), \(y\ge-1\), and
\(y\le1\), minimizing \(y\). Its exact optimum is zero. Dropping the first
row, omitting its negative blocker, or accepting an unnormalized residual of
\(10^{-10}\) can incorrectly yield the cut \(y\le-1\), with order-one
violation at the true optimum.

Normalize equivalent input rows before numerical synthesis and validate
direction-minorant residuals in units of the normalized step bound, accounting
for division by \(-B_ir\). A nearly tangent direction can have a tiny
normalizer even when all input rows have order-one norms, so row normalization
alone is insufficient. Rejecting a direction whose certificate cannot be
validated is safe; omitting one of its actual negative blockers is generally
unsafe. The experiment code uses numerical LPs, not exact rational proof
verification, and its conclusions should be reported with that limitation.

## 6. Prior art and scope of novelty checks

The following primary sources were checked on 2026-10-22. This is an initial
scope check; a search failing to find an identical affine-map separator is not
evidence of novelty.

- Fischetti, Ljubić, Monaci, Sinnl, *Intersection cuts for bilevel optimization*,
  Mathematical Programming (2017). The authors develop bilevel-free sets and
  intersection cuts. A fixed feasible comparison response is already a known
  way to construct a bilevel-free set. Author-hosted manuscript:
  <https://msinnl.github.io/pdfs/MPBjournal-techreport.pdf>.
- Battista and Ralphs, *Improving Directions in Mixed Integer Bilevel Linear
  Optimization*, preprint posted 2025-11-04, updated 2025-12-30. Improving
  directions are explicitly connected to optimality relaxations and
  intersection-cut closures. Raw improving-direction cuts must not be described
  as new: <https://optimization-online.org/2025/11/improving-directions-in-mixed-integer-bilevel-linear-optimization/>.
- Mattia, *The follower optimality cuts for mixed integer linear bilevel
  programming problems*, Soft Computing 27 (2023), 11529–11550. Its scope
  includes continuous follower variables but discrete-leader formulations and
  assumptions differ from the continuous leader case studied here:
  <https://doi.org/10.1007/s00500-023-08379-3>.

The precise candidate to investigate further is the **joint affine response
map plus Farkas LP separator**, especially its use of leader coupling and local
node geometry. The exact example proves a strengthening over the entire x-only
affine value-majorant family. It does not establish that this map construction
is absent from all earlier bilevel, adjustable robust optimization, or
polyhedral multifunction literature.
