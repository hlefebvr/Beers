# Native resource-core price-floor follow-up

This is a targeted LP-LP study of the existing resource-core price-floor
producer. The producer adds globally valid policy-floor rows and remains
default off behind `HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=1`. It detects the
canonical packing structure from model data; the environment variable is
still needed to enable it. Each run used one solver thread, seed0 and a
300-second limit. Raw logs, run freezes and hashes are retained under `raw/`.

## Results

| Case | Mode | Root bound | 300s dual | 300s primal | Nodes | AUTO reference dual |
|---|---|---:|---:|---:|---:|---:|
| OR30x100, quarter-capacity, hard | off control | 13,044 | 13,278 | 17,748 | 353,438 | 13,278 |
| OR30x100, quarter-capacity, hard | full + 3 cores | 14,930 | 14,930 | 18,022 | 403,307 | 13,278 |
| OR30x100, quarter-capacity, hard | full only | 14,930 | 14,930 | 17,737 | 400,560 | 13,278 |
| OR30x250, quarter-capacity, hard | full + 3 cores | 33,930 | 33,930 | 46,383 | 162,863 | 33,239 |
| OR10x250, quarter-capacity, hard | full + 3 cores | 39,265 | 39,265 | 48,215 | 318,382 | 34,941 |
| OR10x250, quarter-capacity, near solved | full + 2 cores | 48,974 | 48,974 | 50,346 | 284,843 | 48,970 |
| OR30x250, half-capacity, near solved | off control | 45,137 | 64,691 | 66,797 | 122,387 | 64,680 |
| OR30x250, half-capacity, near solved | full only | 59,550 | 60,993 | 66,797 | 241,497 | 64,680 |
| OR30x250, half-capacity, near solved | full + 3 cores | 59,550 | 59,806 | 66,797 | 243,575 | 64,680 |
| OR30x500, quarter-capacity, zero AUTO dual | 250-item limit | 67,762 | 67,788 | 96,653 | 73,159 | 67,788 |
| OR30x500, quarter-capacity, zero AUTO dual | 500-item limit | 73,340 | 73,340 | 99,824 | 102,509 | 0 |
| OR30x500, quarter-capacity, zero AUTO dual | 500-item, one budget, full + cores | 69,781 | 69,781 | 97,085 | 83,028 | 0 |
| OR30x500, quarter-capacity, zero AUTO dual | 500-item, one budget, full only | 69,781 | 69,781 | 96,845 | 80,648 | 0 |

The comparisons establish a useful subset. On hard quarter-capacity cases,
the final dual rose by12.4% on OR30x100,2.1% on OR30x250 and12.4% on
OR10x250. Two OR30x500 cases with AUTO dual zero rose to73,340 and69,781
after raising the producer's item ceiling from250 to500. On the second, the
full-only run tied the all-rows dual while finding a better incumbent and
visiting fewer nodes. All remain unsolved at300 seconds. The full-only
OR30x100 arm also matched the four-row arm's dual and found a better
incumbent, so the reduced-core rows added no measured value in those two
comparisons.

The gain is not uniform. On the near-solved half-capacity OR30x250 instance,
the full-only row lifted the root bound by14,413, but the 300-second dual
fell from64,691 to60,993 and nodes nearly doubled. Adding three reduced-core
rows lowered the final dual by another1,187. On the near-solved quarter
capacity OR10x250 instance, the first probe bound already exceeded the
computed full floor; three rows changed the final dual by only4.63 and did
not solve it. The full/core machinery therefore needs an automatic
profitability gate before it can be enabled by default.

OR30x500 had been refused by the former `Settings::max_items=250` guard, not
by a structural mismatch. The header now permits500 items. That change was
built and exercised on two zero-dual instances; it is not a full 500-item
validation campaign. The time-limited solver runs are evidence of bound
value, not a solved-instance census.

## Provisional automatic policy

The source detector recognizes compatible canonical packing models and
validates original KKT columns automatically. The branch now has a
provisional unflagged AUTO profile: one leader budget,6–32 follower
resources, capacity/full-unit-load ratios at most one third, and up to500
items. It adds one full-resource row and omits the reduced-core rounds. The
policy runs only on LP-LP with the native HiGHS auxiliary backend; explicit
`HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0` disables it, while `=1` preserves the
broader manual profile and its child settings.

A30-second smoke verifies the wiring: the eligible OR30x100 instance gets
one full-only row with the variable unset; the measured 15-budget
half-capacity OR30x250 class gets no row; explicit0 suppresses the row on
the eligible OR30x100 instance; explicit1 retains the legacy four-row mode.
The eligible smoke's root is14,930.1 versus13,044.2 under explicit0. Full
eligible-class on/off runs and repeat seeds remain necessary before
removing the provisional label or claiming a population-wide speedup. The
one-third boundary is a profitability filter, not a validity assumption;
the row has its own unconditional KKT proof.

The exact singleton-core audit is separately documented in
[`or810_exact_resource_core_plan.md`](../../docs/or810_exact_resource_core_plan.md).
It found no separation on baseline/full/subset/aggregate archived root
points; the native gains here come from the full policy floor and its effect
on the model relaxation, not from treating an archived single-price point
as a committed branch face.
