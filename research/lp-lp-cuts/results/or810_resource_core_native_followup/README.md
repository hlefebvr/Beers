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

The comparisons establish a useful subset. On hard quarter-capacity cases,
the final dual rose by12.4% on OR30x100,2.1% on OR30x250 and12.4% on
OR10x250. The OR30x500 case with an AUTO dual of zero rose to73,340 after
raising the producer's item ceiling from250 to500. All remain unsolved at
300 seconds. The full-only OR30x100 arm matched the four-row arm's dual and
found a better incumbent, so the reduced-core rows added no measured value
there.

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
built and exercised on one zero-dual instance; it is not a full 500-item
validation campaign. The time-limited solver run is evidence of bound value,
not a solved-instance census.

## Automatic policy status

The source detector recognizes compatible canonical packing models and
validates original KKT columns automatically once invoked. The current user
flag is still manual, so this does not yet help a default AUTO user. A
prospective filter using one leader budget, at least six follower resources,
capacity ratios at most one third, and at most250 items matches the positive
quarter-capacity samples and excludes the measured multi-budget regressions.
Those features are confounded in this small, one-seed sample. We have not
enabled that filter or changed AUTO defaults.

The exact singleton-core audit is separately documented in
[`or810_exact_resource_core_plan.md`](../../docs/or810_exact_resource_core_plan.md).
It found no separation on baseline/full/subset/aggregate archived root
points; the native gains here come from the full policy floor and its effect
on the model relaxation, not from treating an archived single-price point
as a committed branch face.
