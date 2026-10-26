# Common-resource slack-rank timing: three paired seeds

The bounded common-resource rank treatment does not improve the predefined
seven-case cohort. It solves 17/21 instance/seed combinations, versus
21/21 for the original 20-row slack-plus-radial configuration and 20/21
with the experimental cuts off. Against the identical 19-row preparation
control it saves about 1.3% on the common solved set but loses a solve.
No repeatable benefit attributable to the new rank row is established.
Keep automatic release and this experimental child disabled by default.

The mathematical extension, exact synthetic strictness result, and native
validation are recorded in [the common-resource rank note](common_resource_slack_rank.md).
This report concerns measured runtime, including the cost of preparation.
It makes no novelty claim.

## Design and independent checks

All seven coefficient-selected eligible LUNGO cases are retained: five
15-resource OR models and `pb6.dat-50` / `sento1.dat-50` from imkp. Every
case runs with seeds 0, 1 and 2 in all four configurations. The control
disables the experimental cuts. `slack20` enables ordinary conic unit and
slack cuts plus the early radial floor, with a 20-row allowance. `slack19`
uses the same features with a 19-row allowance. `rank19plus1` uses the
identical 19-row base allowance, reserves one additional slot, retains
certified slack clauses, and appends at most one common-resource rank row
after ordinary preparation. Floor-cap strengthening, the old unit-only
rank-three family and the passive global menu are explicitly off.

Runs use LP–LP, a 300-second limit including all preparation, at most three
concurrent jobs, one solver thread, and sequential configurations. No
branching or plunge policy is overridden. The immutable executable and
actual private shared library use source `ec59c9ec1`.

The independent read-only audit rechecks all pin/input SHA-256 entries,
exact seven-log coverage per run, all 84 raw logs, raw environment headers,
parameter files, CLI arguments, completion markers, final statuses, solver
times, all diagnostic fields and their saved-analysis schema, all 72
actual-configuration known-objective preflights, stored reference intervals,
and cross-arm bounds in all 126 same-seed pairs. All pass. Solver statuses
are only optimal or time limit; there are no error/numerical statuses or
soundness flags. Both campaigns completed and finalized during the quota
pause, before this audit.

Reproduce without optimization calls:

```sh
python3 -S research/lp-lp-cuts/scripts/audit_common_slack_rank.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --output research/lp-lp-cuts/results/common_slack_rank_combined
```

The audit takes about 0.2 seconds. Evidence:
[seed-0 campaign](../results/high7_common_slack_rank/analysis.json),
[seed-1/2 campaign](../results/high7_common_slack_rank_repeat/analysis.json),
[combined independently checked records and comparisons](../results/common_slack_rank_combined/combined-analysis.json),
[all 84 records in TSV](../results/common_slack_rank_combined/all-cases.tsv).
No build or solver run accompanied this analysis.

## Pooled end-to-end results

Ratios are candidate/comparator shifted geometric means at shifts 1 / 10;
smaller is faster. Common ratios use only pairs solved by both arms.
Capped ratios retain every planned pair, including timeouts capped at 300
seconds; they are descriptive, not an imputed solve time or PAR2 score.

| Candidate / comparator | Solves | Common | Common ratio 1 / 10 | Capped ratio 1 / 10 | Faster / slower / equal |
|---|---:|---:|---:|---:|---:|
| rank19plus1 / slack19 | 17 / 18 | 17 | 0.986725 / 0.986730 | 0.992453 / 0.992679 | 10 / 6 / 1 |
| rank19plus1 / slack20 | 17 / 21 | 17 | 1.043469 / 1.046176 | 1.103579 / 1.107458 | 8 / 9 / 0 |
| rank19plus1 / off | 17 / 20 | 16 | 1.028055 / 1.024838 | 1.081366 / 1.080197 | 7 / 9 / 0 |
| slack19 / slack20 | 18 / 21 | 18 | 1.050896 / 1.053121 | 1.111971 / 1.115625 | 10 / 8 / 0 |
| slack20 / off | 21 / 20 | 20 | 1.000621 / 0.996469 | 0.979872 / 0.975384 | 9 / 11 / 0 |

Relative to off, rank gains `OR_7` at seed 0, but loses `OR_7` at seed 1
and `OR_9` at all three seeds. Relative to slack20 it gains no solve and
loses those four cases. Relative to slack19 it loses only seed-1 `OR_7`
and gains none. All three `OR_9` slack19 runs also time out; the reserve
effect must therefore be separated from the added rank row.

| Seed | rank / slack19 solves | Common ratio 1 / 10 | Capped ratio 1 / 10 | Actual rank rows |
|---|---:|---:|---:|---:|
| 0 | 6 / 6 | 0.965568 / 0.965651 | 0.970441 / 0.970735 | 3 |
| 1 | 5 / 6 | 0.994324 / 0.994368 | 1.005644 / 1.006070 | 2 |
| 2 | 6 / 6 | 1.001935 / 1.001937 | 1.001656 / 1.001645 | 0 |

For the OR-only 15 pairs, rank solves 11 versus slack20's 15 and off's 14.
Its capped ratios are 1.179159 / 1.180424 against slack20 and 1.065093 /
1.065890 against off. The six imkp pairs all solve, but rank/off ratios
are 1.124373 / 1.126956. The gains within the old slack configuration do
not justify enabling it over the default on imkp.

## All cases and actual rank delivery

Times below are seconds, ordered off / slack20 / slack19 / rank19plus1.
OR abbreviations denote `OR30x100-0.50_<suffix>.dat-50`.

| Case | Seed | Off | Slack20 | Slack19 | Rank19+1 | Rank rows |
|---|---:|---:|---:|---:|---:|---:|
| OR_10 | 0 | 143.32 | 138.30 | 140.54 | 140.13 | 0 |
| OR_10 | 1 | 153.16 | 164.80 | 139.36 | 135.92 | 1 |
| OR_10 | 2 | 167.26 | 140.24 | 137.76 | 137.76 | 0 |
| OR_5 | 0 | 141.48 | 134.72 | 198.72 | 198.56 | 0 |
| OR_5 | 1 | 228.23 | 119.82 | 122.67 | 122.91 | 0 |
| OR_5 | 2 | 126.30 | 138.38 | 166.38 | 167.98 | 0 |
| OR_6 | 0 | 160.85 | 174.54 | 171.39 | 170.98 | 0 |
| OR_6 | 1 | 199.99 | 199.44 | 200.00 | 199.76 | 0 |
| OR_6 | 2 | 179.03 | 174.62 | 184.44 | 185.22 | 0 |
| OR_7 | 0 | 300 TL | 193.64 | 280.37 | 260.81 | 1 |
| OR_7 | 1 | 280.05 | 296.64 | 280.41 | 300 TL | 1 |
| OR_7 | 2 | 298.69 | 201.18 | 294.40 | 294.14 | 0 |
| OR_9 | 0 | 194.42 | 177.43 | 300 TL | 300 TL | 1 |
| OR_9 | 1 | 198.98 | 204.14 | 300 TL | 300 TL | 0 |
| OR_9 | 2 | 196.40 | 196.86 | 300 TL | 300 TL | 0 |
| pb6 | 0 | 25.56 | 31.70 | 31.63 | 31.72 | 0 |
| pb6 | 1 | 32.57 | 29.62 | 29.55 | 29.41 | 0 |
| pb6 | 2 | 26.75 | 28.75 | 28.53 | 28.58 | 0 |
| sento1 | 0 | 77.93 | 101.49 | 95.16 | 83.17 | 1 |
| sento1 | 1 | 76.24 | 106.43 | 103.18 | 103.23 | 0 |
| sento1 | 2 | 72.84 | 100.42 | 85.20 | 84.94 | 0 |

The four rank timeouts have final gaps 2.53%, 6.47% and 5.09% on
`OR_9` seeds 0/1/2, and 0.777% on seed-1 `OR_7`. These losses are not
merely a few milliseconds around the stopping threshold.

## Attribution, unused reserve, and subset claims

All 21 matched rank/slack19 runs have exactly equal reported base unit/slack
row counts, preparation rounds, probes, captures, selector LP counts,
ordinary certified unit counts and selector simplex iterations. These are
the existing prefix/control counters; the logs do not contain a hash of
the complete base coefficient matrix. Native prefix tests supply the
separate source-level evidence. Additional algebraic clause retention is
charged treatment work and increases its slack-candidate counters without
launching additional selector LPs.

Only 5/21 treatments actually add a rank row: seed-0 OR_7, OR_9 and sento1;
seed-1 OR_10 and OR_7. All seed-2 treatments are inactive. Clause pools
contain 0–36 entries, 497 total across runs; 693 rank candidates yield
seven certified candidates and five appended rows. Seed-1 OR_5 has two
certified candidates but no separating appended rank row. A certified
candidate count is not a delivered-cut count. No cutpool/menu delivery is
claimed here: these are static appended main-model rank rows, and all
menu counters remain zero. Preparation takes 0.018–0.108 seconds.

The one-row reserve remains unused in 16/21 cases. Twelve of those cases
stop with a 19-row base while slack20 emits 20 ordinary rows. Three pb6
cases and seed-1 OR_6 do not fill even the original 20-row allowance.
In particular, OR_9 loses all three solves in slack19; two of its three
rank treatments append no rank row. Those losses show why the fixed
reserve is a poor default. The new row also causes a distinct adverse
trajectory on seed-1 OR_7: its matched base solves in 280.41 seconds,
while the rank treatment times out. Seed-0 OR_7 improves over base19 but
remains slower than the original base20 (260.81 versus 193.64 seconds).

All 14 solved, rank-inactive treatments have exactly the same final node
count as slack19. Their small wall-time differences do not establish a
rank effect. The largest positive active comparison is sento1 seed 0:
95.16 to 83.17 seconds, with nodes 162850 to 147767. The repeats add no
rank row, so this is a one-seed signal. Sento1 is faster than slack20 in
all three seeds, but is slower than off in all three. OR_10 is faster
than off in all three seeds, yet the rank row is absent in two, and its
pooled rank/slack19 improvement is only about 0.9%. Neither observation
demonstrates repeatable benefit attributable to this cut.

A further rank experiment should preserve the original ordinary-row
budget rather than silently discard its twentieth row. That is a new
configuration requiring its own tests and matched measurements; these
results do not establish that it will help. Preserve this negative and
the inactive cases regardless of any later outcome.
