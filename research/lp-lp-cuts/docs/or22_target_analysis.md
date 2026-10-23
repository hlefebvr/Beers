# Remaining 22 LUNGO OR targets

This is a read-only raw-data and recorded-results audit. No new native solve,
build or timing measurement was performed. The selected names come from the
frozen LUNGO selection with SHA256
`3184bfa2e65332ad32c7239b04c112371e3cc58ecc07bd6abe1e7ffb16961b54`.
The 22 are exactly the OR members with more than one follower resource;
the other 13 OR instances have one follower resource and several leader budgets.

## Raw structure

All22 have positive matching leader-min/follower-max profit vectors, no
leader-variable objective costs, genuine leader [0,1] boxes, genuine follower
lower0 and no upper bound tighter than1, exactly one bijective unit gate per
item, leader-only nonnegative packing budgets, and strictly positive follower
resource coefficients/capacities. Exact rational scans of every normalized
resource pair found no componentwise dominant follower row: one cannot reduce
these to a single resource by pairwise normalized-row dominance. The original
resource rows are dense in all follower columns. No candidate outcome was used
to choose the cohort.

| Items | Leader budgets | Follower resources | Count |
|---:|---:|---:|---:|
| 100 | 1 | 4 | 2 |
| 100 | 15 | 15 | 5 |
| 250 | 3 | 2 | 1 |
| 250 | 5 | 5 | 2 |
| 500 | 1 | 29 | 1 |
| 500 | 3 | 2 | 7 |
| 500 | 5 | 5 | 4 |

The first structure-prioritized subset is all8 models with two follower
resources: OR5x250-0.25_2.dat-50 and
OR5x500-0.50_{1,10,2,3,6,7,9}.dat-50. These have the lowest-dimensional
resource-price domain, independently of any newly observed solve behavior.
A second subset is the two 100-item/four-resource OR5 models. The five
100-item/fifteen-resource and one500-item/29-resource models stress dimensional
scaling and should remain in any full22 report rather than silently disappear.

## Recorded baselines and comparability

Read schema first from the live evaluation database
`/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db`, then queried
`runs` and `instance_results` read-only. The newest baseline-tagged run is
254 `fbbt-dualfix2-300` (2026-10-07,300s,jobs3,thread1), but it covers NONE of
these22 names. It is therefore not an applicable per-instance reference.

The newest full-coverage300s complementarity reference in that database is
run262 `or-compl-bbd391-300-20261011`, commit
`bbd391e3053b7e247fea01a177b38fe838ad5b91`, jobs3/thread1,
`--no-packing-price-search`, empty environment overrides. This is a historical
reference, not a same-binary control for the new implementation. Run263 is the
same historical binary with its separate spatial resource-price search.
Run272 `rejleaf-base-lungo-lit-300` is newer (2026-10-20) but uses
`--preset literature`; it must not be silently substituted for default native
behavior. Bounds/status/time below come from native-log-derived database
fields. Historical spatial `Timing` excludes preparation, so no symmetric
end-to-end speedup is inferred from its times here.

| Instance | n | UL/LL resources | Complementarity262 status | Primal / dual | Seconds | Spatial263 status/seconds | Literature272 status/seconds |
|---|---:|---:|---|---:|---:|---|---|
| OR10x250-0.50_1.dat-50 | 250 | 5/5 | TL | 71362.406278 / 52251.445722 | 300 | Optimal / 19.008272 | Optimal / 22.3 |
| OR10x250-0.50_2.dat-50 | 250 | 5/5 | TL | 68632.002795 / 48159.043904 | 300 | Optimal / 20.33903 | Optimal / 19.62 |
| OR10x500-0.50_10.dat-50 | 500 | 5/5 | TL | 142531.515752 / 94609.009712 | 300 | Optimal / 97.74019 | TL / 300 |
| OR10x500-0.50_2.dat-50 | 500 | 5/5 | TL | 138253.221976 / 92883.565787 | 300 | Optimal / 75.660463 | TL / 300 |
| OR10x500-0.50_8.dat-50 | 500 | 5/5 | TL | 139661.30401 / 93200.099018 | 300 | Optimal / 56.975011 | TL / 300 |
| OR10x500-0.50_9.dat-50 | 500 | 5/5 | TL | 134648.497094 / 91587.935786 | 300 | Optimal / 58.27922 | TL / 300 |
| OR30x100-0.50_10.dat-50 | 100 | 15/15 | TL | 26734.761527 / 17943.746675 | 300 | Search limit reached / 262.850024 | Optimal / 96.98 |
| OR30x100-0.50_5.dat-50 | 100 | 15/15 | TL | 27676.404188 / 18519.112675 | 300 | Search limit reached / 224.619182 | Optimal / 81.85 |
| OR30x100-0.50_6.dat-50 | 100 | 15/15 | TL | 26443.002066 / 17688.348599 | 300 | Search limit reached / 232.069145 | Optimal / 97.08 |
| OR30x100-0.50_7.dat-50 | 100 | 15/15 | TL | 27127.102853 / 18101.443614 | 300 | Search limit reached / 244.554044 | Optimal / 208.32 |
| OR30x100-0.50_9.dat-50 | 100 | 15/15 | TL | 27962.102445 / 18360.176662 | 300 | Search limit reached / 236.557161 | Optimal / 95.21 |
| OR30x500-0.50_5.dat-0 | 500 | 1/29 | TL | 106655.489146 / 86483.673543 | 300 | TL / 299.995963 | Optimal / 13.39 |
| OR5x100-0.25_5.dat-0 | 100 | 1/4 | TL | 20015.094822 / 14528.866718 | 300 | Optimal / 11.386911 | TL / 300 |
| OR5x100-0.25_7.dat-0 | 100 | 1/4 | TL | 20582.241878 / 15207.782215 | 300 | Optimal / 8.215308 | Optimal / 254.51 |
| OR5x250-0.25_2.dat-50 | 250 | 3/2 | Optimal | 54224.778439 / 54219.806431 | 8.99 | Optimal / 0.658155 | Optimal / 120.24 |
| OR5x500-0.50_1.dat-50 | 500 | 3/2 | Optimal | 141736.709295 / 141724.365872 | 14.3 | Optimal / 1.473843 | Optimal / 23.72 |
| OR5x500-0.50_10.dat-50 | 500 | 3/2 | Optimal | 144577.910286 / 144564.394626 | 14.99 | Optimal / 1.921712 | Optimal / 24.84 |
| OR5x500-0.50_2.dat-50 | 500 | 3/2 | Optimal | 143587.429645 / 143573.281968 | 23.29 | Optimal / 1.457821 | Optimal / 25.46 |
| OR5x500-0.50_3.dat-50 | 500 | 3/2 | Optimal | 140675.420623 / 140661.516589 | 20.85 | Optimal / 1.591018 | Optimal / 21.18 |
| OR5x500-0.50_6.dat-50 | 500 | 3/2 | Optimal | 142365.430399 / 142365.430399 | 15.76 | Optimal / 1.267498 | Optimal / 17.04 |
| OR5x500-0.50_7.dat-50 | 500 | 3/2 | Optimal | 140787.028609 / 140787.028609 | 17.11 | Optimal / 1.266535 | Optimal / 19.43 |
| OR5x500-0.50_9.dat-50 | 500 | 3/2 | Optimal | 140678.418806 / 140678.418806 | 16.18 | Optimal / 1.360144 | Optimal / 21.02 |

Run262 solves8/22; historical spatial263 solves16/22, with the five
15-resource models reaching its50,000-node search limit and the29-resource
model reaching the time limit. These are prior internal results, not new-cut
measurements. Current comparison should use an immutable new pin, explicit
vector-bound off/on controls, sequential configurations, jobs<=3 and one
solver thread. Keep all22 in the report and distinguish gained/lost solves,
common-solved shifted means1/10, and terminal proof-bound movement.

## Prior internal resource-price work

The historical branch already contains
`highs/bilevel/core/packing_price_search.{h,cpp}` and its design document at
commit `bbd391e30`. It detects the whole continuous packing class and runs a
separate best-first spatial tree over vector resource-price boxes. Each box
uses bounded cap-price variables, four McCormick inequalities per item, and
an outward-certified Lagrangian residual-box lower bound. It also constructs
primal/dual witnesses. Current task sources lack that module; this audit did
not establish a deletion from current ancestry. Bounded reuse of its complete
box cover as a global objective cut is internal prior art/adaptation, not a
new vector-price theorem. The two OR5 models were also part of the recent
negative diagonal-policy/pair/aggregate screen; repeating that configuration
is not a new experiment.

## Other valid approaches and traps

1. An inner single-resource follower can use
   `c_i=max_r F_ri/b_r`, cap1. Then `c'y<=1` implies every original follower
   resource. Minimize this restricted follower value over the true leader
   domain to get a global lower bound using the scalar critical-price engine.
   Round c upward and preserve genuine gates. It may be weak, especially at
   high resource dimension. Dropping follower resources instead creates an
   upper bound and is unsafe for this use.
2. Adaptive uniform response `y=tau(x)(1-x)`, with
   `tau=min(1,min_r b_r/[F_r(1-x)])`, is follower-feasible. Its global minimum
   is the minimum of k+1 linear/linear-fractional leader problems:
   `min_X p'(1-x)` and `min_X b_r*p'(1-x)/[F_r(1-x)]`. Charnes–Cooper yields
   LPs; zero denominators need explicit handling. Weighted directions q can
   replace the unit response. These are research candidates, not tested wins.
3. Full vector-price hyperplane arrangements have finitely many vertices,
   but enumerating only a subset is unsafe for a lower objective bound.
   Two resources already permit O(n²) intersections. A complete covering box
   tree can stop safely if its minimum includes every unresolved live box.
4. A scalar dual price extends to one follower resource with many leader
   budgets. Several follower resources require either a vector-price proof,
   an explicitly follower-feasible inner restriction, or a justified exact
   structural reduction. No pairwise dominant-row shortcut applies here.

No mathematical novelty or practical gain is claimed by this target audit.
