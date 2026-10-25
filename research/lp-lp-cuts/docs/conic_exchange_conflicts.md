# Sparse conic exchange conflicts for packing followers

Status, 2026-10-25: research prototype only. All ten saved OR15 root guidance
points admit violated exact certificates. The screen solves 200 small selector
LPs and accepts 31 conflicts, with two to six donors each. Every accepted cut
has violation approximately one. Every selector direction, including all 169
nonimproving directions, passes exact rational replay. No native implementation,
build, or timing campaign was run for this prototype. Runtime value remains
unmeasured.

## Model and certificate

Use the original follower model

```
maximize p'y
subject to F y <= b, 0 <= y <= a, a_i = 1-x_partner(i), 0 <= x <= 1.
```

The receiver's unit gate must be its genuine relevant cap. Extra genuine
upper bounds need their own blocker, and positive lower bounds change the
donor-zero branch. The prototype assumes the raw unit-cap packing structure;
a native producer must admit it through the existing strict raw-data detector.
All genuine follower resources participate in the certificate. Leader rows
never participate.

For receiver i and donors D excluding i, an exact witness consists of positive
rational weights alpha_j satisfying

```
sum_D F_sj alpha_j >= F_si   for every genuine follower resource s,
sum_D p_j alpha_j < p_i.
```

The direction `d_i=1`, `d_j=-alpha_j` is resource nonincreasing and strictly
profit improving. If `y_i<a_i` and every donor has `y_j>0`, choose a positive
step no larger than `a_i-y_i` and `min_D y_j/alpha_j`. This respects every
follower constraint and improves profit, contradicting optimality. Thus every
follower optimum belongs to

```
{a_i-y_i=0} OR {y_j=0 for some j in D}.
```

Each of the `|D|+1` nonnegative quantities `a_i-y_i` and `y_j` has global
upper bound one. At least one is zero, so a globally valid conflict is

```
(a_i-y_i) + sum_D y_j <= |D|,
```

or, in original leader/follower coordinates,

```
x_partner(i) + y_i - sum_D y_j >= 1-|D|.
```

The delivered coefficients and RHS are small exact integers. The certificate
weights do not appear in the cut. The weights need not respect donor capacities
at a unit step: the proof uses a sufficiently small positive step. Strict
profit improvement is essential; zero gain must preserve tied optimal faces.

## Selection and exact replay

The numerical selector minimizes `p_D' alpha`, subject to `F_D alpha>=F_i`
and `alpha>=0`. An extreme optimum has at most the number of resource rows
positive donors. The objective selects an improving direction; it does not
directly minimize support or maximize the conflict's violation. A numerical
LP result is only a candidate, regardless of its reported status.

The first screen uses `y_j>=1-1e-6` for donors and `a_i-y_i>=1-1e-6` for
receivers. It finds cuts at every point, so the implemented fallback using
`y_j>.5` and any positive receiver slack is not needed. With fractional pools,
every resulting unit conflict must still be checked for actual violation;
profitability alone does not ensure separation.

The prototype drops candidate weights at most `1e-10`, rounds retained
nonnegative weights upward on a `2^40` grid, and recomputes every resource
sum exactly. If necessary it multiplies all retained weights by the exact
maximum uncovered resource ratio. A positive receiver resource with no cover
causes refusal. It then recomputes the exact strict profit test. These repairs
are safe because resource coefficients are nonnegative. All 31 accepted
directions passed with scale one; exact profit margins range from 5.18958 to
243.62974. Tiny filtering is never accepted without the complete recheck.

The source contains occasional tiny box/gate residuals. Guidance pools use
clipped points, and the artifact stores both raw and clipped exact violations.
Certificates use the original global boxes and resources and remain independent
of the guidance point or its LP status.

Replay imports no numerical optimization packages. The saved artifact embeds
the original points, complete negative attempts, and exact rational margins.
The input SHA256 is
`86828ea56ab46b75050aa55464e9a9d27c7057631ec2fa050e4bf6c0a0a789af`.
It was read directly in preserved native follower-name order; the collector's
potentially different AUX/item order was not used.

## Complete ten-point screen

The five instances are `OR30x100-0.50_<id>.dat-50`, each with 100 items and
15 resources. The source's earlier stage is literally
`kRoot-kFirst-native-origin-unasserted`, with `exact_native_stage=false`.
The later stage is `kRootDone-before-deferred`. This note preserves that
provenance and does not relabel the earlier stage as an asserted exact first
root callback.

| ID | Stage | Full donors | Full receivers / LPs | Certified violated cuts | Support sizes |
|---|---|---:|---:|---:|---|
| 10 | earlier | 23 | 20 | 1 | 5 |
| 10 | root done | 21 | 19 | 2 | 5,5 |
| 5 | earlier | 24 | 19 | 3 | 3,4,5 |
| 5 | root done | 17 | 20 | 3 | 4,5,3 |
| 6 | earlier | 24 | 21 | 5 | 6,4,3,5,6 |
| 6 | root done | 18 | 22 | 1 | 4 |
| 7 | earlier | 25 | 20 | 8 | 4,6,5,4,4,5,6,5 |
| 7 | root done | 23 | 18 | 5 | 4,2,4,4,5 |
| 9 | earlier | 24 | 21 | 1 | 4 |
| 9 | root done | 23 | 20 | 2 | 6,5 |

All 200 selectors returned optimal; 169 directions fail the exact strict
profit test and remain recorded. No donor or receiver pool was widened. The
complete diagnostic, including exhaustive exact individual-pair checks, took
4.08 seconds with one LP solver thread, under a 60-second allowance. This is
a Python mechanism cost, not native runtime evidence.

## Relationship to existing families

The existing `packing_strategy_cuts.cpp::strict_exchange` certifies each donor
separately. `precedence_cuts` uses those individual implications.
`aggregate_cuts` aggregates resources over sets in which every donor separately
passes that same strict test. In contrast, none of these 31 supports contains
a donor individually capable of a profitable resource-nonincreasing exchange
for its receiver. Some instances have one to three unrelated strict pairs
elsewhere; this screen does not claim that every existing pair or aggregate
row is absent or that their full closure cannot overlap.

The general `response_cuts::separate_direction` already supports improving
directions and a blocker CGLP. With this conic direction its blockers are the
receiver cap and donor lower bounds, so the new conflict is a specialization
of that established improving-direction principle. Its automatic direction
menu currently uses a full response, single coordinates, and coordinate pairs;
it does not solve this multi-donor selector. The useful change proposed here
is cheap sparse direction discovery plus an integer-coefficient conflict
without an additional blocker CGLP. No publication novelty is claimed; conic
dominance and continuous cover/conflict arguments are plausible existing
descriptions of this construction.

The prior policy/pair/aggregate native screens were negative, as recorded in
`highs/bilevel/docs/measured_negatives.md`. Their negative evidence remains
intact. These exact root violations establish a distinct mechanism worth
testing, not an end-to-end improvement.

## Strict analytic example beyond global floor and maximality

Take profits `(3/2,1,1)`, resource columns `(2,2),(3,1),(1,3)`, capacities
`(4,4)`, unit gates, and leader budget `sum x<=1`. Receiver 0 has a conic
exchange with donors 1 and 2 and weights `(1/2,1/2)`: resource cover equals
`(2,2)` and donor profit cost is one, strictly below `3/2`. Each donor alone
needs weight two and costs two. No individual profitable exchange exists
between any ordered pair of items.

At `x=0, y=(0,1,1)`, both resources are tight and profit is two. Therefore the
point satisfies the global objective floor two and the complete maximality
union, including every cut implied solely by that union. It violates
`x_0+y_0-y_1-y_2>=-1` by one. The true follower optimum at `x=0` is `5/2`.

The global bilevel optimum is two: the follower value is concave in the gate
vector (it is the minimum of dual affine functions), hence also concave in x.
Its minimum over `x>=0,sum x<=1` is attained at a simplex vertex. Exact primal
and dual witnesses in the artifact certify vertex values `5/2,2,13/6,13/6`.
Interdicting the receiver attains two. This proves strictness beyond that
global floor plus maximality. It does not claim strictness beyond the complete
fixed-policy family, which can enforce the full follower value at `x=0`.

The synthetic replay also rejects the tied variant with receiver profit one.

## Reproduction

From the solver worktree:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 research/lp-lp-cuts/scripts/prototype_conic_exchange.py --points /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or15-root-price-points/points.json --seconds 60 --output research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json
python3 -S research/lp-lp-cuts/scripts/prototype_conic_exchange.py --replay research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json
```

The replay reports 200 checked directions, 31 accepted root certificates,
and the checked synthetic case. The `-S` invocation demonstrates that replay
does not require site packages or invoke an LP solver.

A native follow-up should retain strict raw structural admission, original
gate partner indices, bounded single-thread selectors and probe accounting,
exact or outward-certified direction checks, integer row delivery, and no
automatic activation. A fresh root round can expose a different donor pool,
but the current experiment makes no multi-round closure or timing claim.
