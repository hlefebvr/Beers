# Aggregate exchange cuts for packing followers

The aggregate family below is valid under continuous interdiction variables
and supplies content not implied by all individual exchange cuts together
with all diagonal packing-policy cuts. The proofs use genuine follower
constraints and global leader boxes only. No computation, build, or timing
experiment was run for this note; its strictness example is analytic.

## Follower model and the common exchange disjunction

Use the native follower convention

\[
 \max\{p^\top y: Wy\le b,\quad 0\le y_j\le u_j(1-x_{g(j)})\},
 \qquad W\ge0,\ b\ge0,\ 0\le x\le1.
\]

An ungated item instead has a genuine constant upper bound. Other genuine
constant upper bounds can also be present. For a receiver item `i`, the
capacity used below must actually be its relevant cap: a tighter constant
upper bound cannot be ignored in favor of the interdiction gate.

For every donor \(j\in S_i\), suppose there is a certified scalar
\(\rho_{ij}>0\) such that

\[
 \rho_{ij}W_{ki}\le W_{kj}\quad\text{for every resource }k,
 \qquad p_i\rho_{ij}>p_j.
 \tag{1}
\]

If the receiver is below its cap and \(y_j>0\), a sufficiently small
exchange \(\epsilon(\rho_{ij}e_i-e_j)\) respects all genuine follower
constraints and strictly improves profit. Hence, at every follower optimum,

\[
 t_i=1\quad\text{or}\quad y_j=0\quad\text{for every }j\in S_i,
 \qquad t_i:=x_{g(i)}+y_i/u_i\in[0,1].
 \tag{2}
\]

All donors in \(S_i\) share the same receiver blocker. Consequently the
pairwise implications combine into the stronger common disjunction

\[
 \{t_i=1\}\ \vee\ \{y_j=0\text{ for all }j\in S_i\}.
 \tag{3}
\]

For an ungated receiver use \(t_i=y_i/u_i\). The same argument applies:
the receiver's genuine constant upper bound is the common blocker.

The strictness in (1) matters. A zero-profit-change exchange cannot exclude
optimistic follower choices on a tied optimal face. All original resource
rows must enter (1), even when only one resource row is later used to
aggregate donor variables.

## Weighted donor aggregation

Let \(v_j\ge0\) for \(j\in S_i\), and let \(M_i\ge0\) be a genuine
global upper bound on \(\sum_{j\in S_i}v_jy_j\). Then

\[
 \sum_{j\in S_i}v_jy_j\le M_i t_i
 \tag{4}
\]

is valid. On the saturated branch it is the upper bound defining \(M_i\);
on the other branch its left side is zero and its right side is nonnegative.

Taking a single donor with \(v_j=1\) and \(M_i=U_j\), where \(U_j\) is
a genuine global donor upper bound, recovers
\(y_j/U_j\le t_i\). Thus the family contains the individual exchange
cuts. It can strengthen their sum whenever joint resource restrictions give

\[
 M_i<\sum_{j\in S_i}v_jU_j.
\]

An auxiliary packing LP can help find a tight \(M_i\), but a maximization
LP's primal feasible objective is a **lower** bound on that maximum. A valid
cut requires a certified upper bound: for example a checked dual certificate
with numerical residual compensation. Merely using an auxiliary primal
objective would be unsafe. The following specialization needs no such LP.

## Resource aggregation with a receiver term

Fix a genuine resource row \(r\), and define

\[
 D_{ir}:=\sum_{j\in S_i}W_{rj}y_j,\qquad
 c_{ir}:=\min\{W_{ri},\ b_r/u_i\}.
\]

Then the following is globally valid:

\[
 \boxed{D_{ir}+c_{ir}y_i\le b_r t_i.}
 \tag{5}
\]

**Saturated branch.** Here \(t_i=1\). Nonnegativity allows all other
items to be dropped from the original resource row, and \(c_{ir}\le W_{ri}\)
gives \(D_{ir}+c_{ir}y_i\le b_r\).

**Zero-donor branch.** Here \(D_{ir}=0\). Since
\(c_{ir}\le b_r/u_i\) and \(x_{g(i)}\ge0\),

\[
 c_{ir}y_i\le b_ry_i/u_i
 \le b_r(x_{g(i)}+y_i/u_i)=b_rt_i.
\]

For an ungated receiver the last inequality is equality before comparing
\(c_{ir}\), so (5) remains valid with \(t_i=y_i/u_i\).

When \(W_{ri}u_i\le b_r\), the coefficient is \(c_{ir}=W_{ri}\), and
(5) is the originally proposed formula

\[
 \sum_{j\in S_i}W_{rj}y_j+W_{ri}y_i
 \le b_r(x_{g(i)}+y_i/u_i).
 \tag{6}
\]

The clamp in (5) removes the need for this capacity guard. In particular,
when \(W_{ri}u_i>b_r\), (5) simplifies to

\[
 \sum_{j\in S_i}W_{rj}y_j\le b_r x_{g(i)}.
 \tag{7}
\]

The receiver term in (5) strengthens the resource-weight version of (4)
with \(M_i=b_r\), because \(c_{ir}y_i\ge0\). With the same resource
row and right-hand side, using all certified donors in \(S_i\) dominates
using a smaller subset. Choosing different weighted bounds can produce
other, incomparable cuts.

More generally, suppose an independently certified packing inequality is
\(\sum_{j\in S_i}v_jy_j+c_i y_i\le M_i\), with nonnegative
coefficients and \(M_i\ge0\). Replacing \(c_i\) by
\(\min(c_i,M_i/u_i)\) and multiplying the right side by \(t_i\)
gives the same two-branch proof. Original resource rows provide the cheapest
certificates of this form.

## Strictness beyond the initial combined families

Consider three follower items with

\[
 \max\ 2y_i+y_j+y_k,\qquad
 y_i+y_j+y_k\le1,\qquad
 0\le y_\ell\le1-x_\ell,\qquad 0\le x_\ell\le1.
\]

Item `i` strictly dominates both donors. Items `j` and `k` tie, so neither
can generate a strict exchange cut against the other. The candidate

\[
 x=(1/2,1/2,1/2),\qquad y=(1/10,2/5,2/5)
\]

satisfies the follower constraints: total resource usage is \(9/10\).
Both individual exchange cuts hold because

\[
 y_j=y_k=2/5\le x_i+y_i=3/5.
\]

It also satisfies **every diagonal policy cut**. For the base packing
domain \(q\ge0,\ \sum q\le1\), the strongest diagonal policy at this
`x` has value

\[
 \max_q\{2(1-x_i)q_i+(1-x_j)q_j+(1-x_k)q_k\}=1,
\]

which equals the selected follower profit
\(2(1/10)+2/5+2/5=1\).

The aggregate resource cut (5), however, requires

\[
 y_i+y_j+y_k\le x_i+y_i,
 \quad\text{equivalently}\quad y_j+y_k\le x_i.
\]

Its violation is \(4/5-1/2=3/10\). This is a strict separation example
against the complete diagonal-policy family plus all individual strict
exchange cuts. It establishes additional relaxation content, not a native
solver speedup.

## Necessary guards and counterexamples

1. **Omitting the clamp or capacity guard is invalid.** Take an ungated
   receiver with \(u_i=1\), resource coefficient \(W_{ri}=2\), and
   capacity \(b_r=1\). At a follower optimum using only that receiver,
   \(y_i=1/2\), the unguarded (6) would require \(1\le1/2\).
   The clamped (5) instead reads \(1/2\le1/2\).
2. **Every resource must certify the exchange.** If the receiver uses a
   second resource that a donor does not use, a zero-capacity second row
   can force the receiver to zero while the donor remains optimal and
   positive. Certifying dominance from only the aggregation row would
   produce an invalid cap-or-zero implication.
3. **A tighter original receiver upper bound is a real blocker.** If it
   lies below the gate cap, the receiver can hit that constant bound while
   donors remain positive and \(t_i<1\). Use an appropriate disjunction
   including that bound or refuse the gated formula. The initial native
   detector's precedence-cap guard already takes the refusal approach.
4. **Positive donor lower bounds change the zero branch.** The exchange
   only proves the donor is at its lower bound; it does not prove zero.
   The present formulas require genuine lower bounds zero.
5. **Local bounds require local validity.** A node-specific donor upper
   bound or packing domain cannot define a globally pooled \(M_i\) unless
   globally recertified. The same restriction applies to node-specific
   receiver caps. Root cuts using only the original global domain remain
   valid at every descendant.

## Implementation direction and prior art

A cheap separator can reuse certified donor sets from the existing exchange
detector. For each receiver and original resource row, accumulate donor
activity, add the clamped receiver term, and compare against \(b_rt_i\).
Emit only the most violated rows with the same original-bound rounding and
small-coefficient compensation as the current packing module. Precomputing
donor sets avoids repeating all pairwise resource checks in every closure
round. Dense aggregate rows cost more downstream than three-nonzero pair
cuts, so usefulness must be measured under the full native solve clock.

The native source now implements this specialization under the default-off
`HBS_PACKING_AGGREGATE` gate. It precomputes certified donor sets once per
root closure, emits at most 32 new receiver/resource pairs per round, and
normalizes each aggregate before conservative coefficient conversion.
`check/bilevel/TestPackingAggregateCuts.cpp` contains the strictness example,
tied-face preservation, row-unit scaling, clamp and omitted-resource
counterexamples, an ungated case, and aggregate-only delivery with target
annotation/type preservation. The implementation agent did not build or
execute these checks while the earlier timing campaign was active; validation
and measured benefit remain separate requirements.

The underlying common-disjunction convexification is standard
[disjunctive programming](https://www.sciencedirect.com/science/article/pii/S016750600870342X),
not a new general principle. No first-in-literature claim is made for these
packing specializations.

[Fischetti, Ljubić, Monaci, and Sinnl, *Interdiction Games and
Monotonicity*](https://msinnl.github.io/pdfs/independentSystems-techreport.pdf)
studies binary interdiction with potentially continuous followers. Its
equation (35) gives the same weighted base-packing separation used by the
diagonal policy family. Its Theorem 6 instead supplies leader-variable
dominance inequalities that retain at least one optimum and use leader
coefficients. The follower exchange and aggregate arguments here preserve
every follower optimum for continuous interdiction boxes and never use
leader rows. This is a difference in validity regime, not evidence of
publication novelty. Binary-variable lifting from that paper should not be
transferred to the present continuous-leader setting without a new proof.
