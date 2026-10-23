# Critical-price bounds with several leader budgets

This note derives the extension from one to several leader budgets while
retaining one genuine follower resource. It is a whole-problem objective
certificate. Leader constraints occur in the global minimization domain,
never in a certificate that an alternative follower response is feasible.
The derivation does not establish a new mathematical cut family or a runtime
improvement; implementation validation and timing are separate evidence.

## Model and finite-price reduction

Let

\[
X=\{x\in[0,1]^n:Wx\le A\},\quad
W\in\mathbb R_{\ge0}^{m\times n},\quad A\ge0,
\]

and let the follower's stored maximization problem be

\[
\phi(x)=\max\{p^Ty:a^Ty\le B,\quad0\le y_i\le1-x_i\},
\quad p>0,\quad a>0,\quad B\ge0.
\]

The leader minimizes \(c_0+\phi(x)\) over \(X\). There are no other leader
costs, follower resources, or leader/follower coupling rows. The boxes and
the assumption \(A\ge0\) make \(X\) nonempty and compact. Genuine original
follower bounds must not be tighter than the displayed domain. Actual native
rows are normalized as \(-Wx\ge-A\) at the leader level and \(\le\) at the
follower level. Original integer leader declarations may be relaxed to this
domain to give a valid lower bound in MIP–LP mode; exactness is only claimed
for the continuous domain.

Follower LP duality gives

\[
\phi(x)=\min_{\lambda\ge0}
\left[B\lambda+\sum_i(p_i-\lambda a_i)_+(1-x_i)\right].
\]

For fixed \(x\), the expression is piecewise affine in the scalar
\(\lambda\), with all breakpoints in

\[
\Lambda=\{0\}\cup\{p_i/a_i:i=1,\ldots,n\}.
\]

An affine piece attains its minimum at an endpoint unless it is constant,
in which case an endpoint is still optimal. Beyond the last breakpoint the
expression is \(B\lambda\), which is nondecreasing; a flat terminal ray
also has its finite endpoint in \(\Lambda\). Thus every fixed leader point
has an optimal follower dual price in the same finite set. The number and
shape of leader budget rows do not affect this set.

Both outer operations are minimizations, so

\[
\mathrm{OPT}-c_0
=\min_{\lambda\in\Lambda}
\left[B\lambda+\sum_i g_i(\lambda)-
\max_{x\in X}g(\lambda)^Tx\right],
\qquad g_i(\lambda)=(p_i-\lambda a_i)_+.
\]

For one budget the inner maximum is a fractional knapsack. For several
budgets it is an ordinary bounded LP. Enumerating at most \(n+1\) such LPs
is a polynomial solution method in exact arithmetic. More generally, the
same finite-price reduction applies to any nonempty compact leader domain
inside the unit box that is independent of follower variables; a tractable
linear-optimization oracle for that domain gives a tractable algorithm.
The native extension deliberately targets nonnegative packing budgets only.

## A dual certificate that does not trust LP tolerances

For any finite vector \(\mu\ge0\), write \(q=W^T\mu\). Every \(x\in X\)
satisfies

\[
g^Tx=\mu^TWx+(g-q)^Tx
\le A^T\mu+\sum_i(g_i-q_i)_+.
\]

The second term uses only \(0\le x\le1\). Hence

\[
D(\lambda,\mu)
=B\lambda-A^T\mu+\sum_i\min\{g_i(\lambda),q_i\}
\]

is a lower bound on the corresponding fixed-price leader minimum. At an
optimal dual vector it is exact by LP strong duality. An approximate LP
solve may select \(\mu\), but neither its objective value, its feasibility
status, nor its dual residual is part of the validity proof.

In particular, finite row duals may be converted to the appropriate sign
and projected componentwise onto the nonnegative orthant. Any resulting
vector is admissible. A wrong sign convention or inaccurate dual can weaken
the result severely, but does not invalidate a correctly recomputed
certificate. Nonfinite duals and arithmetic overflow must refuse or use a
separately verified finite candidate. At \(\mu=0\), the certificate reduces
to \(B\lambda\), which explains why a weak zero-price certificate can make
the entire bound trivial.

For each true critical price, certify
\(L_\lambda\le D(\lambda,\mu_\lambda)\). Then

\[
L=\min_{\lambda\in\Lambda}L_\lambda
\le\mathrm{OPT}-c_0,
\qquad p^Ty\ge L
\]

is a valid global row for the full bilevel feasible set. The leader
objective offset is excluded from the row and included exactly once in
reported total bounds. Root validity makes the row valid in descendants.
A stronger bound obtained using restrictions unique to a node would instead
be local to that node unless separately recertified globally.

## Numerical and stopping requirements

- Cover every true price, including zero. A minimum over only processed
  prices can exceed the full minimum. An incomplete scan must install no
  row, unless there is an independently valid lower certificate for every
  omitted price; the initial implementation uses refusal.
- Evaluate the certificate over an outward enclosure of each exact ratio,
  not only its rounded center. Merge coincident rounded centers by the hull
  of their enclosures. Objective coefficients for the auxiliary LP may use
  the center; the proof only uses the resulting finite nonnegative vector.
- Compute every product and sum in \(A^T\mu\) and \(W^T\mu\) with outward
  interval arithmetic. The expression contains a subtraction of the former,
  so rounding its upper endpoint is essential for a lower certificate.
- Clamping a lower endpoint to zero is safe for a quantity independently
  known nonnegative, such as \(W^T\mu\). Do not use helper routines requiring
  nonnegative interval arguments on a negative lower endpoint introduced by
  outward addition without accounting for it.
- Per-price maxima across several independently certified dual vectors are
  safe. For example, comparing current LP duals and the preceding price's
  dual vector can improve strength. The final operation across prices is a
  minimum, not a maximum.
- LP time/iteration limits control work only. Early termination at one price
  still permits an arbitrary nonnegative dual certificate there, but all
  remaining prices must also be covered before global installation. A full
  wall stop with unprocessed prices refuses the bound.
- Preserve raw pre-presolve data and original primal column indices.
  Selected-solution follower optimality reductions cannot shrink the
  alternative-response domain used in the proof. Private auxiliary models
  must carry no complementarity annotations or original integrality.
- Final coefficient omission needs the same bound compensation as the
  single-budget implementation: dropping a positive \(p_i y_i\) term from
  a \(\ge\) row requires subtracting its genuine maximum contribution.

## Analytic test and unsafe controls

Take two items with \(p=(2,1)\), \(a=(1,1)\), \(B=1\), and two leader
budgets \(x_1\le1/2\), \(x_2\le1/2\), in addition to the unit boxes.
The follower optimum is minimized at \(x=(1/2,1/2)\), where
\(y=(1/2,1/2)\) and \(p^Ty=3/2\). The three fixed-price minima at
\(\lambda=0,1,2\) are \(3/2,3/2,2\). Corresponding dual vectors are
\((2,1)\), \((1,0)\), and \((0,0)\).

Dropping the first leader budget gives optimum \(1/2\); dropping the second
gives optimum \(1\). Thus using both rows provides a strictly stronger bound
than either individual-row relaxation. The resource is active at the full
problem's optimum, so this test is not merely an unconstrained-follower sum.

Processing only \(\lambda=2\) would produce the unsafe bound \(2>3/2\).
Another unsafe approach is to subtract the objective of a merely feasible
leader gain solution. Using \(x=0\) at every price would give a minimum of
\(2\), again excluding the true optimum. The recomputed dual certificate
avoids both mistakes.

## The thirteen LUNGO OR targets

The previous raw structure audit identified thirteen OR models with one
follower resource and several leader-only budgets. A read-only exact-rational
check additionally verified positive matching objectives, unit boxes,
bijective exact unit gates, genuine follower bounds, positive follower
weights, and nonnegative leader packing coefficients/capacities. This is
structural evidence, not a native admission or performance result.

All thirteen have 500 leader and 500 follower variables, 500 gate rows, and
one follower resource row. The table counts distinct exact rational prices,
including zero:

| Instance | Leader budgets | Prices | Follower capacity |
|---|---:|---:|---:|
| OR10x500-0.25_2.dat-100 | 9 | 501 | 59440 |
| OR10x500-0.25_5.dat-100 | 9 | 501 | 60708 |
| OR10x500-0.25_9.dat-100 | 9 | 501 | 59993 |
| OR30x500-0.25_1.dat-100 | 29 | 499 | 60820 |
| OR30x500-0.25_10.dat-100 | 29 | 501 | 61368 |
| OR30x500-0.25_2.dat-100 | 29 | 501 | 61400 |
| OR30x500-0.25_4.dat-100 | 29 | 500 | 62713 |
| OR30x500-0.25_8.dat-100 | 29 | 500 | 63238 |
| OR5x500-0.25_10.dat-100 | 4 | 501 | 63260 |
| OR5x500-0.25_2.dat-100 | 4 | 501 | 64260 |
| OR5x500-0.25_3.dat-100 | 4 | 501 | 63068 |
| OR5x500-0.25_4.dat-100 | 4 | 501 | 60841 |
| OR5x500-0.25_6.dat-100 | 4 | 500 | 59850 |

Input paths and hashes are recorded by the earlier
[structure audit](../results/native_validation_auto/structure-audit.json).
Approximately 500 related leader LPs per instance make reuse of one LP and
objective-only updates worthwhile. The certificate itself has roughly
\(k mn\) budget/item products; the largest target uses about 7.3 million.
These work estimates do not establish a runtime improvement.

## Literature status

[Carvalho, Lodi and Marcotte (2018)](https://www.sciencedirect.com/science/article/abs/pii/S0167637717302870)
give a polynomial algorithm for continuous bilevel knapsack interdiction.
[Fischer and Woeginger (2020)](https://www.sciencedirect.com/science/article/pii/S0167637720301450)
give an O(n log n) algorithm for the one-budget-per-player class. Their model
has continuous leader and follower item fractions and the same interdiction
gates. These are direct prior art for the successful single-budget solver
specialization. The native full-price implementation is not an implementation
of their fastest algorithm.

[Chen, Wu and Zhang (ICALP 2022)](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2022.39)
study interdiction with several packing budgets at each level and discuss
the earlier continuous knapsack algorithms. Their main approximation results
use binary decisions; they should not be cited as proving the particular
continuous certificate above.

A targeted search of these primary sources and related continuous-knapsack
papers did not locate an explicit statement of this same several-leader-
budget bound formula. That is limited negative search evidence, not evidence
of mathematical novelty. The extension above follows directly from the same
finite scalar-price representation and ordinary LP duality. It should be
described as a certified implementation/generalization of known algorithmic
content, without a first-publication claim. The related generic response,
policy and shared-disjunction cuts likewise retain the contribution limits
recorded in [the literature review](literature.md) and
[aggregate exchange notes](aggregate_exchange_candidates.md).
