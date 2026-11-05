# Paired AUTO resource-core census on the eligible OR810 subset

## Result

The frozen cohort contains 60 OR cases: OR10 and OR30, 100/250/500 items,
ten seeds per cell, quarter-capacity instances, and the single leader-budget
variant. The provisional AUTO detector admits this entire cohort. Each case
was run with the same pinned executable, one solver thread, seed 0 and a
300-second limit. The paired control sets
`HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0`; AUTO leaves that variable unset.
Three pairs ran concurrently. Both arms timed out on all 60 cases.

AUTO improved the final dual bound in **59/60** pairs. There were 38 gains
above 1,000, two effectively flat gains below 10, and one regression of about
41. The median paired dual gain was **1,335**. No case was solved by either
arm. The cut is therefore a reliable root-bound improvement on this selected
class, but the bound lift does not close these cases within five minutes.

| Follower resources / items | Better bounds | Dual gain, median (range) | Median gap change | Median node ratio |
|---|---:|---:|---:|---:|
| 9 / 100 | 10/10 | 1,444 (1,222–1,701) | −7.50 pp | 1.35 |
| 9 / 250 | 10/10 | 4,701 (4,263–5,251) | −9.60 pp | 1.12 |
| 9 / 500 | 10/10 | 732 (119–1,693) | −0.80 pp | 1.06 |
| 29 / 100 | 9/10 | 1,255 (−41–1,652) | −6.76 pp | 1.21 |
| 29 / 250 | 10/10 | 791 (3–1,091) | −1.78 pp | 1.08* |
| 29 / 500 | 10/10 | 1,773 (845–70,577) | −1.91 pp | 1.07 |

`pp` means percentage points. The 29-resource/500-item mean gain is 15,352,
skewed by one case whose off-arm dual bound was zero. AUTO raises that case's
dual bound to 70,577, reducing its gap from 100% to 27.23%; it remains
unsolved. The 29-resource/250-item median node ratio uses eight pairs because
two off-arm logs do not provide a parseable node total. Raw logs are preserved
outside the repository and bound to their rows by SHA-256 in the CSV.

The node ratios show the cost of adding the root row: median node growth is
about 35% on 9/100, 12% on 9/250, 6% on 9/500, 21% on 29/100, 8% on 29/250,
and 7% on 29/500. Bound changes are consistent, but several cells trade
smaller gaps for larger search trees. This experiment does not establish that
AUTO solves a broader part of the 810-case set.

## Interpretation and next measurement

The full-resource policy floor is valuable for the eligible subset, most
clearly at 9 resources/250 items, 29 resources/100 items, and the 29-resource
zero-dual outlier. Root-only floors still leave every case open at 300 seconds.
The next useful bound-tightening step is to inspect committed node domains:
identify when resource-price columns are fixed at zero, evaluate the existing
certified core rows over those domains, and count hypothetical bound
improvements or prunes with descendant work. Do not infer a node face from a
zero value at the LP point. The instrumentation and mapping requirements are
laid out in [the exact resource-core plan](or810_exact_resource_core_plan.md).

## Reproduction and evidence

- Runner: [`run_or810_resource_core_auto_census.py`](../scripts/run_or810_resource_core_auto_census.py)
- Summarizer: [`summarize_or810_resource_core_auto_census.py`](../scripts/summarize_or810_resource_core_auto_census.py)
- Frozen cohort and executable/input hashes: [`execution-freeze.json`](../results/or810_resource_core_auto_eligible60/execution-freeze.json)
- Per-case outcomes and log hashes: [`per_instance.csv`](../results/or810_resource_core_auto_eligible60/per_instance.csv)
- Cell and overall statistics: [`summary.json`](../results/or810_resource_core_auto_eligible60/summary.json)

Raw logs and incremental execution state remain at
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-resource-core-auto-eligible60`.
