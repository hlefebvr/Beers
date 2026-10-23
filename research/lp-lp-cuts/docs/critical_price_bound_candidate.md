# Critical-price whole-problem objective bound

The candidate applies to **all 30 knapsack-interdiction/KP instances in
LUNGO** under their LP–LP relaxation. It exploits a known tractable special
case rather than proposing a new bilevel cut theorem. It can deliver a
strong root objective row cheaply, but native timing evidence must determine
whether this is useful over the current solver.

Carvalho, Lodi and Marcotte's 2018 paper gives a polynomial algorithm for
continuous bilevel knapsack interdiction. Fischer and Woeginger's 2020 paper
improves the running time to O(n log n). These are direct prior art for
solving this class; the proposed implementation uses a simpler complete
critical-price enumeration with fractional-knapsack dual certificates.
See the primary publisher pages for
[Carvalho–Lodi–Marcotte](https://www.sciencedirect.com/science/article/abs/pii/S0167637717302870)
and
[Fischer–Woeginger](https://www.sciencedirect.com/science/article/pii/S0167637720301450).
The latter is **2020**, not 2021. The author-hosted 2018 PDF was inaccessible
through its web protection during this audit; the publisher pages were read.

## Exact special case and applicability audit

Write the follower in stored maximization convention as

\[
 \phi(x)=\max\{p^T y:\ a^T y\le B,\ 0\le y_i\le1-x_i\},
 \qquad p_i>0,\ a_i>0.
\]

The leader minimizes \(c_0+p^T y\), with its feasible choices

\[
 X=\{x:\ 0\le x\le1,\ w^T x\le A\},\qquad w\ge0,\ A\ge0.
\]

The raw native leader row is normalized as \(-w^T x\ge-A\). The first
implementation requires exact identical stored `du==dl>0`, zero `cu`, one
leader-only budget, one positive-weight follower resource, exact bijective
unit gate rows, zero genuine follower lower bounds, and original follower
upper bounds at least one. No names or family labels enter detection.
Additional leader/follower couplings, extra resources, equalities, tighter
constant follower upper bounds, or near-gate patterns are refused. Original
integer types do not affect the continuous lower bound; for `mip-lp` it is
still valid but need not be exact for the integer-leader problem.

A read-only audit parsed the original MPS/AUX files for the 30 names selected
by `family=knapsack-interdiction/kp` in the evaluator's current `lungo.csv`.
It compared coefficients using Python rational arithmetic; it ran no LP,
MIP, follower solve or benchmark. Every model passes the structural conditions
above, and every follower profit and resource weight is strictly positive.
Every instance contains **four or five zero leader weights**; free
interdictions must be handled rather than rejected or divided by zero.
All leader original boxes are [0,1], each follower has its genuine lower
bound zero and no tighter upper bound than its unit gate. The MPS leader
objective coefficients equal the negated AUX minimization coefficients,
which become positive stored follower maximization coefficients.

The complete audit summary is:

| Instance | Items | Zero leader weights | Distinct critical prices including zero |
|---|---:|---:|---:|
| `interKP-300-100-4-1` | 300 | 4 | 101 |
| `interKP-300-100-4-2` | 300 | 4 | 101 |
| `interKP-400-100-1-2` | 400 | 4 | 367 |
| `interKP-400-100-2-2` | 400 | 4 | 288 |
| `interKP-400-100-3-1` | 400 | 4 | 99 |
| `interKP-400-100-3-2` | 400 | 4 | 99 |
| `interKP-400-100-4-1` | 400 | 4 | 99 |
| `interKP-400-100-4-3` | 400 | 4 | 99 |
| `interKP-400-100-5-1` | 400 | 4 | 100 |
| `interKP-400-100-5-2` | 400 | 4 | 100 |
| `interKP-400-100-8-1` | 400 | 4 | 51 |
| `interKP-400-100-8-2` | 400 | 4 | 51 |
| `interKP-500-100-1-1` | 500 | 5 | 450 |
| `interKP-500-100-1-2` | 500 | 5 | 450 |
| `interKP-500-100-1-3` | 500 | 5 | 450 |
| `interKP-500-100-1-4` | 500 | 5 | 450 |
| `interKP-500-100-2-1` | 500 | 5 | 339 |
| `interKP-500-100-2-2` | 500 | 5 | 339 |
| `interKP-500-100-2-3` | 500 | 5 | 339 |
| `interKP-500-100-3-1` | 500 | 5 | 100 |
| `interKP-500-100-3-2` | 500 | 5 | 100 |
| `interKP-500-100-3-3` | 500 | 5 | 100 |
| `interKP-500-100-4-1` | 500 | 5 | 100 |
| `interKP-500-100-4-2` | 500 | 5 | 100 |
| `interKP-500-100-4-3` | 500 | 5 | 100 |
| `interKP-500-100-5-1` | 500 | 5 | 100 |
| `interKP-500-100-5-2` | 500 | 5 | 100 |
| `interKP-500-100-5-3` | 500 | 5 | 100 |
| `interKP-500-100-8-1` | 500 | 5 | 51 |
| `interKP-500-100-8-2` | 500 | 5 | 51 |

The 30 models have 300–500 items and 51–450 distinct prices. There are 138
zero leader-weight coordinates in total, no zero follower weights, and no
zero profits. This audit establishes structural applicability, not runtime
benefit. It used a short standalone read-only parser and wrote its transient
JSON summary to `/tmp/lungo-critical-price-structural-audit.json`; no source
or benchmark input was modified by the scan.

## Finite critical prices and minimization order

Follower LP duality gives, for every fixed leader point,

\[
 \phi(x)=\min_{\lambda\ge0}\left\{
 B\lambda+\sum_i(p_i-\lambda a_i)_+(1-x_i)\right\}.
\]

This convex piecewise-linear expression in \(\lambda\) attains its minimum
at zero or at a breakpoint \(p_i/a_i\); if a flat optimal ray occurs, its
finite endpoint is included. Define \(\Lambda=\{0,p_i/a_i:i=1,\dots,n\}\).
Because both outer operations are minimizations,

\[
 \mathrm{OPT}-c_0
 =\min_{\lambda\in\Lambda}\left[
 B\lambda+\min_{x\in X}\sum_i g_i(\lambda)(1-x_i)\right],
 \quad g_i(\lambda)=(p_i-\lambda a_i)_+.
\]

The inner problem is a fractional knapsack: maximize \(g^T x\) under the
leader budget. Positive-gain items with zero leader weight are interdicted
for free; the remaining items are ordered by \(g_i/w_i\). A direct version
with k distinct follower prices takes O(k n log n), at most O(n² log n).
The cited faster algorithm avoids this repeated sorting. The simpler
version is adequate to test whether an objective row pays on 300–500 items.

**Cover every critical price.** Taking the minimum over only a processed
subset can exceed the true optimum and is unsafe as a lower-bound row.
A wall or deterministic-budget stop before complete enumeration therefore
returns no certificate and installs no row. Deduplication must preserve
nearby true breakpoints, not just compare approximate prices with a tolerance.

## A lower certificate, not a greedy primal value

A feasible greedy interdiction solution gives an upper bound on each inner
*minimization* value after subtracting its gain. It is not by itself a safe
lower certificate. Instead use a feasible dual of the gain maximization.
For any \(\mu\ge0\),

\[
 \max_{x\in X}g^T x
 \le A\mu+\sum_i(g_i-\mu w_i)_+.
\]

Consequently

\[
 D(\lambda,\mu)=B\lambda-A\mu+
   \sum_i\min\{(p_i-\lambda a_i)_+,\mu w_i\}
\]

is a lower bound on the leader LP at that critical price. Strong duality
makes it exact for an optimal \(\mu\). A greedy threshold chooses a useful
nonnegative \(\mu\), but **any** finite nonnegative value preserves validity:
sorting errors can weaken the certificate, not invalidate it. A zero-cost
item contributes zero to this sum, correctly reflecting its free interdiction.

Compute a certified \(L_\lambda\le D(\lambda,\mu_\lambda)\) for every
critical price. Then

\[
 L=\min_{\lambda\in\Lambda}L_\lambda\le\mathrm{OPT}-c_0
\]

and the ordinary original-primal row \(p^T y\ge L\) is globally valid for
the full bilevel problem. It adds no dual/product variables, changes no
original integrality, and preserves registered complementarity pairs.

The numerical implementation uses outward one-ULP long-double intervals
for every basic operation in D, including an enclosure of each exact ratio
\(p_i/a_i\). Equal rounded price centers merge by the **hull** of all their
intervals, so every true breakpoint remains covered. The lower endpoint of
D over that interval bounds every critical price it contains; this directly
accounts for ratio-rounding error without a fragile point estimate. It
refuses non-IEEE arithmetic, unsafe compiler arithmetic modes, or a process
rounding mode other than round-to-nearest. The final row RHS is rounded down.
If the native sink would drop a small positive profit coefficient, the RHS
is decreased by that item's genuine maximum contribution, using \(y_i\le1\).

The analytic class is exactly solvable. The native result is a conservative
floating-point lower bound, potentially below that exact value because of
outward intervals or a suboptimal chosen dual threshold. No tolerance-based
primal LP objective is relabeled as a proven lower bound.

## Relation to the native certificate regime

This is explicitly a **whole-problem objective-bound certificate**. The
leader budget defines the minimization domain X. It is never added to a
follower feasibility domain or used to assert an alternative follower
response is feasible. The follower dual representation uses only its genuine
resource and gate/bound rows. The two scopes are separate in the proof and
in the module interface.

The repository prohibits leader rows in a *follower-optimality certificate*.
That rule does not mathematically prohibit a valid bound on the global
bilevel optimum derived using leader feasibility, but the new category must
be reviewed as such. Calling this a follower-response certificate would be
incorrect: with two items, unit leader budget, and equal follower profits,
\(x=(1,1),y=0\) can be follower-optimal over the box while violating the
leader budget and this positive objective row. That point is outside the
full bilevel feasible set, which is exactly why the whole-problem bound may
be stronger than follower-plus-box primal cuts.

Use raw pre-presolve data for both levels. The strict detector now activates
the bound automatically by default; `HBS_CRITICAL_PRICE_BOUND=0` opts out.
Only structurally matching models retain a raw-data snapshot for this family. `Stats.certified_lower_bound` includes the
leader objective offset; the appended row uses the linear lower bound and
excludes the offset, so it is counted exactly once. Local-node use could
solve the same whole problem with additional node restrictions, but its row
would be node local unless globally recertified. The first implementation
is root only and global.

## Limits and validation

- This is known special-case algorithmic content expressed as an objective
  row, not a publication-novel cut family.
- Negative alignment between leader and follower objectives changes the
  outer operation to a min–max and invalidates the simple exchange of minima.
  The first detector accepts only exactly identical positive objectives.
- Extra follower resources require a multidimensional price domain. Sampling
  a few dual prices can overestimate the follower value and produce an unsafe
  lower bound on the leader optimum. The single-resource proof does not
  justify such a shortcut.
- Extra leader rows involving y destroy the exact leader-only domain X used
  here. Dropping them could yield a valid relaxation, but that is outside the
  strict initial implementation and must not be described as exact coverage.
- A complete deterministic scan admission check and a wall backstop prevent
  partial certificates. Current settings cap n at 2,000 and conservatively
  require allowance for n(n+1) price/item evaluations.

The native test file covers analytically solved two-item models, zero-cost
interdictions, interior non-dyadic prices, nearly tied prices, objective
offsets, incomplete-budget refusal, arithmetic-mode refusal, nonmatching
structure refusal, automatic-default/explicit-on/opt-out delivery controls, coefficient-drop
compensation, and preservation of leader types/pair indices. Parent owns
build/test execution and actual KP timing. A matched immutable pin and
same-binary gate-off control are required before claiming value on LUNGO.

## Independent exact verification helper

[`verify_critical_price_exact.py`](../scripts/verify_critical_price_exact.py)
parses the original integer MPS/AUX data independently of the native detector
and uses integer arithmetic plus Python `Fraction`. At a reduced rational
price \(\lambda=P/Q\), it forms integer gains
\(G_i=\max(0,p_iQ-Pa_i)\), handles zero-cost interdictions first, sorts the
remaining gain/weight ratios by exact cross-products, and uses at most one
fractional interdiction item. The price value is exactly

\[
 \frac{BP+\sum_iG_i-\max\{G^Tx:w^Tx\le A,0\le x\le1\}}{Q}.
\]

It covers zero and every distinct exact rational follower price, reconstructs
a minimizing leader point, and independently solves its follower by exact
profit/weight ordering. The follower witness must reproduce the rational
minimum exactly and satisfy all original gates, boxes and budgets. No native
LP/MIP solver is imported or invoked.

The helper can read completed native log directories and compare final bounds
and incumbents against the exact value. A native printed critical-price lower
bound is checked with an allowance for its displayed last digit; native
`Optimal` incumbents are checked at the solver's relative-gap tolerance.
Input hashes accompany the result. Its parser strictly requires this integer
single-resource class and rejects unsupported MPS objective offsets; the
native offset path is covered separately by analytic tests.

Exact verification scans and sorting are computational work. Run the helper
only after timing campaigns finish, then store its JSON as independent
correctness evidence. At the time this helper was prepared, it had deliberately
not been executed while the matched KP timing campaign was running.


Completed native evidence now verifies all 30 exact optima and feasible
witnesses, with no flags across 180 matched native logs. The computation ran
only after the three-seed timing campaign completed. See
[NATIVE_LUNGO_REPORT.md](NATIVE_LUNGO_REPORT.md) and the committed exact JSON.
