# Prior art and candidate contribution boundaries

Research notes, checked against primary sources on 22 October 2026. This is a
targeted search, not an exhaustive novelty certificate. Statements headed
“derivation” below are our mathematical observations; they are not attributed to
the cited authors. No claim of first publication is established here.

## Scope and notation

The follower is the continuous LP

\[
 \phi(x)=\min\{d^\top u:Bu\ge b-Ax\}.
\]

All follower bounds belong to these rows. The optimistic feasible set consists
of pairs satisfying the leader constraints, original follower feasibility, and
\(d^\top y=\phi(x)\). Let \(P=\{z:Hz\le h\}\), with
\(z=(x,y)\), be a nonempty current LP relaxation containing every bilevel-feasible
point in the node. It can contain leader coupling constraints, branch decisions,
and previously valid cuts. Crucially, the alternative follower decision \(u\)
is tested against the original follower constraints only.

## Closest directly relevant literature

1. **Audet, Haddad, Savard (2007), “Disjunctive cuts for continuous linear
   bilevel programming,” Optimization Letters 1, 259–267.** The paper explicitly
   addresses continuous variables at both levels and derives linear relaxation
   cuts from a duality-based disjunctive reformulation. Generic KKT disjunction
   cuts are therefore established prior art. The GERAD report page incorrectly
   labels the journal; the publisher confirms Optimization Letters.
   [Publisher and DOI](https://doi.org/10.1007/s11590-006-0024-3),
   [author institution report](https://www.gerad.ca/en/papers/G-2006-12).

2. **Audet, Savard, Zghal (2007), “New branch-and-cut algorithm for bilevel
   linear programming,” JOTA 134, 353–370.** Uses the relation between continuous
   bilevel programs and mixed 0–1 programs to derive Gomory-like cuts, followed
   by branch-and-bound. This is a necessary comparison for proposals presented
   as the first continuous bilevel branch-and-cut method.
   [Author institution report](https://www.gerad.ca/en/papers/G-2004-13),
   [DOI](https://doi.org/10.1007/s10957-007-9263-4).

3. **Kleinert, Labbé, Plein, Schmidt (2020 online / 2021 volume), “Closing the
   gap in linear bilevel optimization: a new valid primal-dual inequality,”
   Optimization Letters 15, 1027–1040.** Direct LP–LP prior art: aggregate strong
   duality, replace leader-dependent row expressions with bounds, and strengthen
   with McCormick envelopes. The authors explain root separation and bound
   tightening using auxiliary LPs. A bound-aggregated strong-duality cut or its
   McCormick strengthening must be treated as a baseline, not as a new family.
   [DOI](https://doi.org/10.1007/s11590-020-01660-6),
   [author preprint](https://martinschmidt.squarespace.com/s/bilevel_lp_lp_branch_and_cut_preprint.pdf).

4. **Fischetti, Ljubić, Monaci, Sinnl (IPCO 2016 / Mathematical Programming
   2018), “On the use of intersection cuts for bilevel optimization.”** Develops
   bilevel-free sets and intersection cuts in a general mixed-integer bilevel
   setting. The framework assumes bounded integer leader variables influencing
   the follower. This does not make the free-set/intersection-cut construction
   itself new when used with a continuous follower.
   [Author full-text report](https://msinnl.github.io/pdfs/MPBjournal-techreport.pdf).

5. **Battista, Ralphs (2025 preprint), “Improving Directions in Mixed Integer
   Bilevel Linear Optimization.”** Connects improving-direction oracles,
   feasibility checking, valid inequalities, and closures. Its stated assumptions
   include integer linking leader variables and integer-valued follower slacks;
   integer shifts in its free sets cannot simply be retained for LP–LP models.
   Nonetheless, “use an improving follower direction to generate a free set” is
   already an established mechanism.
   [Abstract](https://arxiv.org/abs/2511.03566),
   [full text, assumptions and Section 3](https://arxiv.org/html/2511.03566v2).

6. **Tanınmış, Gaar, Lee, Ljubić, Sinnl (October 2026 preprint), “On solving
   integer bilevel optimization problems with a non-convex quadratic follower
   objective function using disjunctive cuts.”** Combines improving-direction
   bilevel-free sets with a cut-generating LP for an all-integer problem class.
   A continuous LP specialization must explain the actual change in the free
   set or separation problem rather than claim CGLP generation itself.
   [Primary preprint](https://arxiv.org/abs/2610.01197).

7. **Mattia (2023), “The follower optimality cuts for mixed integer linear
   bilevel programming problems,” Soft Computing 27, 11529–11550.** Studies
   follower optimality and no-good cuts, reformulations, and their relative
   strength. The method assumes integer leader linking decisions (possibly
   after binarization), so these results do not supply the joint affine map
   construction below. The term “follower optimality cut” alone is already used.
   [Open primary article, especially Sections 1.2 and 2.1](https://doi.org/10.1007/s00500-023-08379-3).

8. **Ketkov, Prokopyev (September 2026 preprint), “On the Tightness of Standard
   Relaxations for Mixed-Integer Bilevel Linear Programs.”** Rules out a
   polynomial-time bound improvement that is strict for *every* continuous
   min–max instance having an initial gap, unless P=NP. It does not rule out
   useful cuts for subsets, fixed leader dimension, or exponentially expensive
   separation. The user's requested scope is fully consistent with this limit.
   [Primary full text, precise research question and Theorem 1](https://arxiv.org/html/2609.10233v1).

## Candidate focus: relaxation-certified affine follower response maps

### Derivation and exact LP certificate

Choose an affine map \(T(z)=Kz+k\) satisfying

\[
 B T(z)\ge b-Ax\qquad\text{for every }z=(x,y)\in P. \tag{M-feas}
\]

Follower optimality immediately implies the valid linear inequality

\[
 d^\top y\le d^\top T(x,y). \tag{M-cut}
\]

Let \(E_x z=x\) and \(E_y z=y\). By polyhedral LP duality, a certificate for
(M-feas) is a nonnegative matrix \(\Lambda\) with

\[
 \Lambda H=-BK-AE_x,\qquad
 \Lambda h\le Bk-b,\qquad \Lambda\ge0. \tag{M-cert}
\]

The implication follows by multiplying \(Hz\le h\) by \(\Lambda\). Conversely,
for nonempty \(P\), validity of each finite affine row inequality admits such a
certificate. Thus maximizing

\[
 d^\top\hat y-d^\top(K\hat z+k)
\]

subject to (M-cert) is an LP in \(K,k,\Lambda\), giving the most violated map cut
at \(\hat z\) in this unrestricted affine-map family. The identity map
\(T(z)=y\) is always feasible when \(P\) includes follower feasibility, so the
LP cannot falsely report a need for a map to exist. Its violation is bounded
above by the true follower objective gap at \(\hat x\). Coefficient bounds or
secondary norm minimization can be used for numerical stability; they restrict
the searched family and should be reported.

This certificate may use **upper-level constraints on the current pair**
\((x,y)\) to prove that the competitor \(T(x,y)\) is follower feasible. It must
not append upper-level rows to \(B T\ge b-Ax\). The image need not satisfy the
upper level, node branches on the selected response, or old optimality cuts.

Maps certified over the root relaxation give global cuts. Maps certified over a
node relaxation give cuts valid in that subtree. Restricting a valid map's
domain preserves validity, and enlarging the certified map family at deeper
nodes can yield stronger separation.

### Primary sources closest to this construction

**Robust affine decision rules.** Ben-Tal, Goryashko, Guslitzer, Nemirovski,
“Adjustable robust solutions of uncertain linear programs,” Mathematical
Programming 99 (2004), 351–376, studies affine adjustable decisions and tractable
robust counterparts. Treating \(z\in P\) as a parameter set and certifying an
affine follower-feasible selection is an instance of this established toolkit.
The robust counterpart and its LP dualization are not new here.
[Author full text](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf),
[DOI](https://doi.org/10.1007/s10107-003-0454-y).

**Improving mappings and persistency.** Shekhovtsov, “Maximum Persistency in
Energy Minimization,” CVPR 2014, studies linear maps on relaxation polytopes and
objective comparisons, including LP verification and searching over restricted
mapping families. This is adjacent rather than direct LP–LP bilevel prior art:
its purpose is discrete persistency, whereas (M-cut) retains the original
leader decision and compares follower responses. A broad claim that optimizing
over feasible maps for optimality consequences is new would be unsafe.
[Author full text](https://cmp.felk.cvut.cz/~shekhovt/publications/shekhovtsov-2014-improving-mappings-CVPR-final-copy.pdf),
[publisher proceedings PDF](https://openaccess.thecvf.com/content_cvpr_2014/papers/Shekhovtsov_Maximum_Persistency_in_2014_CVPR_paper.pdf).

**Search result and defensible positioning.** Targeted combinations of “bilevel”
with “affine response”, “affine maps”, “feasible response maps”, “affine decision
rules”, “Farkas”, “dominance cuts”, and “optimality cuts” did not identify a
primary paper using exactly (M-cert) to synthesize joint \((x,y)\)-dependent
follower competitor cuts over a current continuous bilevel relaxation. This is
negative search evidence, not proof of novelty. A defensible working claim is:

> We investigate relaxation-certified affine follower response-map cuts for
> continuous linear bilevel optimization, using the full node relaxation to
> certify original-follower feasibility of affine competitors.

The candidate contribution is the specialization, the use of joint relaxation
geometry and local information, and any proved strength/efficiency results.
The follower comparison principle, affine policies, Farkas certificates, and
generic disjunctive cuts should all be credited as established ingredients.

### A strictness witness against leader-only value envelopes

Take \(x\in[-1,1]\) and follower variables \((t,s)\in[0,1]^2\). The follower
minimizes \(t\) subject additionally to \(t\ge x\), so
\(\phi(x)=\max(0,x)\). Impose upper-level coupling constraints
\(s\ge x\) and \(s\ge-x\). The strongest concave majorant of \(\phi\) over the
leader interval is \((x+1)/2\), yielding

\[
 t\le(x+1)/2.
\]

The joint map

\[
 T_t(x,t,s)=(x+s)/2,\qquad T_s(x,t,s)=0
\]

is original-follower feasible over the full relaxation: \(s\ge|x|\) proves
\(T_t\ge0\) and \(T_t\ge x\), and \(x,s\le1\) proves \(T_t\le1\). It gives

\[
 t\le(x+s)/2.
\]

The relaxation point \((x,t,s)=(0,0.4,0)\) satisfies the leader-only envelope
but violates the map cut. For nonzero \(x\), the image's zero \(s\) may violate
the upper coupling constraints; this does not affect validity. This witness
isolates the benefit of using \(y\)-dependent coefficients and full relaxation
geometry. It does not establish dominance over all primal-dual or disjunctive
cut families.

## Value-envelope and leader-only affine-policy baselines

### Derivation

For a compact leader polytope \(X=\operatorname{conv}\{v^1,\ldots,v^N\}\)
contained in the finite domain of \(\phi\), convexity of the LP value function
implies that the concave envelope is

\[
 \operatorname{cav}_{X}\phi(x)=
 \max\left\{\sum_j\lambda_j\phi(v^j):
    \sum_j\lambda_jv^j=x,\ \sum_j\lambda_j=1,\ \lambda\ge0\right\}.
\]

An affine majorant with minimum value at \(\hat x\) is obtained by

\[
 \min_{a,\beta}\ a^\top\hat x+\beta
 \quad\text{s.t.}\quad a^\top v^j+\beta\ge\phi(v^j)\quad\forall j.
\]

Then \(d^\top y\le a^\top x+\beta\) is valid over \(X\). On a simplex the
unique vertex interpolant is the exact concave envelope; follower optimizers
at its vertices interpolate to a feasible affine policy achieving that bound.
On a box, all \(2^{n_x}\) vertices can be needed. This construction is standard
convex geometry, not an established novelty result of this project.

Any leader-only affine feasible policy \(u=Fx+g\) yields an affine majorant
\(d^\top(Fx+g)\). Consequently, the vertex-envelope LP is at least as strong at
the separation point as any such policy over the same domain. General joint
maps escape this leader-only comparison because their right side depends on
\(y\), as the strictness witness shows. An envelope of \(z\mapsto\phi(E_xz)\)
over *all* of \(P\) would again dominate every joint affine-map majorant at a
point; enumerating the vertices of \(P\) can be much more expensive.

The related simplex affine-policy principle is old in adjustable robust
optimization; see Bertsimas and Goyal, “On the power and limitations of affine
policies in two-stage adaptive optimization,” Mathematical Programming 134
(2012), 491–531, [DOI](https://doi.org/10.1007/s10107-011-0444-4), and the
authors' [primary presentation](https://www.lnmb.nl/pages/conferences/from2000/lunteren2010/Bertsimas1.pdf).

### Applicability cautions

- A box containing the node's leader projection may include follower-infeasible
  vertices. Finite vertex values must be verified; one must not silently replace
  infeasible values with finite numbers. Verified feasible vertices guarantee
  feasibility over their convex hull.
- Sampling interior leader points and interpolating their values does not in
  general give a majorant over the whole node domain.
- Dual supporting hyperplanes of a minimizing LP value function are
  *underestimators*. Inserting one directly on the right of
  \(d^\top y\le\cdot\) is generally invalid outside its optimality region.
- Restricting the follower to leader coupling constraints or selected-response
  branch bounds changes its value function and can create invalid cuts.

## Improving-direction and critical-region directions

For the \(\ge\) follower convention, take a direction \(r\) with
\(d^\top r<0\). At any follower optimum, at least one row in
\(I(r)=\{i:B_i r<0\}\) must be tight; otherwise a sufficiently small positive
step along \(r\) is feasible and improves the objective. Thus

\[
 \bigvee_{i\in I(r)}\{B_i y=b_i-A_i x\}
\]

is valid. Continuous scaling removes the fixed unit-step thresholds common in
integer improving-direction free sets. Sparse sign patterns can yield compact
blocking disjunctions. The disjunctive cut machinery is standard, and the link
to dual-support hitting sets follows from Farkas' lemma; this should be treated
as a candidate continuous specialization pending an LPCC literature check.

Likewise, an optimal LP basis gives an affine response on its primal-feasibility
region. A node wholly inside that region can use the exact affine value cut.
A partially covered node needs a valid disjunction including the outside of the
region, or a complete region cover. Parametric LP regions and their
disjunctive convexification are established concepts; useful novelty would have
to lie in region selection, safe partial covering, or computational integration.

## Recommended comparison and claim discipline

Compare high-point and KKT relaxations, Kleinert–Labbé–Plein–Schmidt aggregate
strong-duality/McCormick cuts, leader-only policies, vertex envelopes when
tractable, and selected complementarity/dual-support disjunctions. Report the
map certificate domain and coefficient restrictions, exact follower gaps,
normalized violations, resulting bounds, separation time, and failures.

For small instances, independently maximize every proposed cut's violation over
each enumerated follower-optimal primal-dual face. This includes tied optima
and upper coupling constraints. It checks both mathematical construction and
implementation signs. Illustrative constructed examples demonstrate separation
mechanisms; varied generated instances and independently sourced benchmarks
are needed for claims about practical performance.

The strongest current candidate for further investigation is the joint affine
map separator with full-relaxation Farkas certificates. Envelope and
improving-direction constructions are useful baselines and possible special
cases, but carry substantially clearer prior-art overlap.
