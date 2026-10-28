# Slack-clause CGLP: preregistered holdout

The holdout does not retain the exploratory gains on OR `_5` or `pb6.dat-50`. Both are slower in aggregate on new seeds 3/4/5. The full seven-case cohort is about 2% faster on common solves, with large seed variation and no solve gain. This supports keeping the module experimental and off by default; it does not establish an automatic trigger or a reliable general speedup.

All **42 completed logs, 21 paired case-seeds and 36 saved actual-configuration preflights** are retained. All use immutable executable/library pin `lp-slack-clause-cglp-7dde0945a`, 300s including preparation, jobs 3 and one solver thread. Arm order is control/one-row at seed3, one-row/control at seed4, control/one-row at seed5. All seven cases and both OR `_7` timeout pairs remain in the denominator. The frozen plan predates holdout outcomes and names OR `_5`/pb6 gains, OR `_7` lost-solve risk and OR `_9` regressions as hypotheses. No source or trigger tuning took place for this holdout.

Exploratory seeds 0/1/2 are described in the [earlier report](SLACK_CLAUSE_CGLP_TIMING_REPORT.md). They are not pooled into any holdout number below.

## Full-cohort and per-seed timing

Ratios below one favor one-row. Shifted geometric means use final main solver `Timing` on the common solved set, including discovery, native captures, CGLPs, certification and installation. Capped ratios include every pair with runtime capped at 300s; they are descriptive summaries affected by deadlines.

| Scope | One / off solves | Common / all pairs | Faster / slower | Shift1 / shift10 | Capped1 / capped10 | Gained / lost |
|---|---:|---:|---:|---:|---:|---:|
| Holdout pooled | 19 / 19 | 19 / 21 | 9 / 10 | 0.979778 / 0.978573 | 0.981699 / 0.980719 | 0 / 0 |
| Seed 3 | 7 / 7 | 7 / 7 | 1 / 6 | 1.149996 / 1.149202 | 1.149996 / 1.149202 | 0 / 0 |
| Seed 4 | 6 / 6 | 6 / 7 | 5 / 1 | 0.810126 / 0.807917 | 0.835033 / 0.834445 | 0 / 0 |
| Seed 5 | 6 / 6 | 6 / 7 | 3 / 3 | 0.982752 / 0.980694 | 0.985217 / 0.983623 | 0 / 0 |

Seed4 supplies the large pooled improvement; the one-row profile is about 15% slower at seed3, 19% faster at seed4, and 2% faster at seed5. Matching seeds and alternating arm order do not remove trajectory or run-level variation. Three paired seeds do not establish statistical significance.

## Preregistered hypotheses and every instance

| Instance | One / off shift1 / shift10 | Common / all seeds | Faster / slower | Gained / lost |
|---|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 0.839264 / 0.837640 | 3 / 3 | 2 / 1 | 0 / 0 |
| OR30x100-0.50_5.dat-50 | 1.089668 / 1.090270 | 3 / 3 | 1 / 2 | 0 / 0 |
| OR30x100-0.50_6.dat-50 | 1.043174 / 1.043215 | 3 / 3 | 1 / 2 | 0 / 0 |
| OR30x100-0.50_7.dat-50 | 1.007459 / 1.007459 | 1 / 3 | 0 / 1 | 0 / 0 |
| OR30x100-0.50_9.dat-50 | 0.904508 / 0.904198 | 3 / 3 | 2 / 1 | 0 / 0 |
| pb6.dat-50 | 1.050295 / 1.050146 | 3 / 3 | 1 / 2 | 0 / 0 |
| sento1.dat-50 | 0.968545 / 0.973449 | 3 / 3 | 2 / 1 | 0 / 0 |

OR `_5` fails the gain hypothesis: one-row is slower in seeds3/5 and faster only in seed4; pooled shift1/10 ratios are 1.089668/1.090270. The exploratory all-seed improvement therefore does not reproduce. Pb6 also fails: the seed4 improvement is only 0.11s, seed3 is 0.12s slower and seed5 is 4.48s slower; pooled ratios are 1.050295/1.050146. No three-for-three holdout gain survives for either named favorable instance.

OR `_7` has no gained or lost solve: both arms solve seed3 close to the deadline (297.64/299.86s off/one), and both time out at seeds4/5. The exploratory lost-solve risk does not recur as an arm-specific loss, but the difficult deadline behavior persists. OR `_9` does not retain its exploratory regression: it improves at seeds3/4 and regresses at seed5, with pooled ratios 0.904508/0.904198. These outcomes are retained even though they reverse the exploratory directions.

| Seed | Instance | Off s | One-row s | Off nodes | One nodes |
|---:|---|---:|---:|---:|---:|
| 3 | OR30x100-0.50_10.dat-50 | 137.47 | 146.82 | 221972 | 231680 |
| 3 | OR30x100-0.50_5.dat-50 | 120.85 | 181.67 | 203339 | 319676 |
| 3 | OR30x100-0.50_6.dat-50 | 168.29 | 182.17 | 295193 | 302240 |
| 3 | OR30x100-0.50_7.dat-50 | 297.64 | 299.86 | 525682 | 504904 |
| 3 | OR30x100-0.50_9.dat-50 | 191.37 | 187.14 | 317097 | 317666 |
| 3 | pb6.dat-50 | 32.92 | 33.04 | 83859 | 83859 |
| 3 | sento1.dat-50 | 85.41 | 132.27 | 153279 | 210521 |
| 4 | OR30x100-0.50_10.dat-50 | 257.88 | 147.15 | 378668 | 236290 |
| 4 | OR30x100-0.50_5.dat-50 | 151.67 | 119.81 | 258981 | 210629 |
| 4 | OR30x100-0.50_6.dat-50 | 172.52 | 187.88 | 315301 | 327896 |
| 4 | OR30x100-0.50_7.dat-50 | 300.00 (TL) | 300.00 (TL) | 494055 | 481690 |
| 4 | OR30x100-0.50_9.dat-50 | 260.11 | 190.66 | 415147 | 323559 |
| 4 | pb6.dat-50 | 29.36 | 29.25 | 82423 | 82423 |
| 4 | sento1.dat-50 | 83.53 | 66.01 | 148725 | 124856 |
| 5 | OR30x100-0.50_10.dat-50 | 141.49 | 137.34 | 230480 | 205840 |
| 5 | OR30x100-0.50_5.dat-50 | 121.88 | 132.77 | 219329 | 240227 |
| 5 | OR30x100-0.50_6.dat-50 | 175.44 | 168.94 | 301076 | 293629 |
| 5 | OR30x100-0.50_7.dat-50 | 300.00 (TL) | 300.00 (TL) | 507247 | 569701 |
| 5 | OR30x100-0.50_9.dat-50 | 197.17 | 203.58 | 338539 | 346857 |
| 5 | pb6.dat-50 | 28.21 | 32.69 | 75434 | 83611 |
| 5 | sento1.dat-50 | 86.84 | 64.35 | 153281 | 120613 |

## Delivered sources and main-root attribution

Each one-row arm is allowed at most one installed row. Source attempts are not installed-cut counts, and the main solving report’s total Cuts counter includes ordinary cut families. The source-prefix artifact retains the exact first delivered receiver, donors, weights, resource map, mathematical/mapped violation and all-term counts independently of timing status.

| Instance | Seed3 rows / donors / terms | Seed4 rows / donors / terms | Seed5 rows / donors / terms |
|---|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 1 / 4 / 6 | 1 / 1 / 3 | 1 / 1 / 3 |
| OR30x100-0.50_5.dat-50 | 1 / 1 / 3 | 1 / 1 / 3 | 1 / 4 / 6 |
| OR30x100-0.50_6.dat-50 | 1 / 3 / 5 | 1 / 1 / 3 | 1 / 1 / 3 |
| OR30x100-0.50_7.dat-50 | 1 / 1 / 3 | 1 / 1 / 3 | 1 / 2 / 4 |
| OR30x100-0.50_9.dat-50 | 1 / 1 / 3 | 1 / 1 / 3 | 1 / 4 / 6 |
| pb6.dat-50 | 0 / 0 / 0 | 0 / 0 / 0 | 1 / 3 / 5 |
| sento1.dat-50 | 1 / 1 / 3 | 1 / 2 / 4 | 1 / 1 / 3 |

| Arm | Delivered rows | Certified / expected terms | Inactive cases | Final captured / flat | Preparation sum / max s | Module sum / max s |
|---|---:|---:|---:|---:|---:|---:|
| control | 0 | 0 / 0 | 0 | 0 / 0 | 0.00 / 0.00 | 0.000000 / 0.000000 |
| one-row | 19 | 72 / 72 | 2 | 19 / 19 | 2.50 / 0.25 | 2.463112 / 0.252150 |

Pb6 seeds3/4 install no row and have identical off/one node counts (83859 and 82423 respectively); their ±0.12s moves cannot be attributed to an installed CGLP row. Pb6 seed5 installs one row and is 4.48s slower. Thus the preregistered pb6 timing hypothesis fails alongside the absence of delivery in two holdout seeds.

Every delivered source is logged valid and independently re-certified by the module, has positive mathematical and actual violation, and covers donor-count+2 terms. Summary certified/expected terms equal the delivered-source totals. Old conic/slack/rank/radial installation counters remain zero and their installation tags are absent. This is a log-level certificate coverage check; quiet logs do not provide full multipliers for independent numerical proof replay.

The main root relaxation is identical at printed precision in all 21 pairs. Only OR `_9` changes after-separation and initial B&B bounds: the candidate is weaker at seed3 and stronger at seeds4/5. Neither main-bound direction consistently predicts its timing direction.

All available final native captures after installation are flat to 1e-9 relative tolerance. Native first-LP capture objectives are auxiliary guidance, not main root bounds. Root heading values have limited printed precision; the initial main B&B bound is separately retained in the [root pairing](../results/slack_clause_cglp_holdout_audit/main-root-pairing.json).

| Seed / instance | Changed printed main-root fields | Off relaxation / separated / B&B start | One relaxation / separated / B&B start |
|---|---|---:|---:|
| 3 / OR30x100-0.50_9.dat-50 | root_after_separation_printed, main_bb_initial_bound | 18282.0 / 18292.8 / 18292.82087 | 18282.0 / 18282.0 / 18281.96566 |
| 4 / OR30x100-0.50_9.dat-50 | root_after_separation_printed, main_bb_initial_bound | 18282.0 / 18282.0 / 18281.96566 | 18282.0 / 18292.8 / 18292.82087 |
| 5 / OR30x100-0.50_9.dat-50 | root_after_separation_printed, main_bb_initial_bound | 18282.0 / 18282.0 / 18281.96566 | 18282.0 / 18292.8 / 18292.82087 |

Flat auxiliary captures do not show that a row is irrelevant; source-point violation does not show a main-root gain. Off/on compares the complete preparation and row package. A probe-only/no-row arm would be needed to separate capture/discovery effects from installed-row effects.

## Integrity and reproduction

The audit independently reparses 42 final main reports, statuses, exit codes and runner completion markers; 36 saved preflight logs and their six known objectives; all six frozen parameter sets and timing-log knob values; 14 input-file hashes; every immutable-pin manifest entry, and 16 pinned source hashes against the recorded commit. Stored-reference and paired primal-versus-proven-dual checks use the solver’s 1e-4 relative gap tolerance. Flags: **0**. No logs or outcomes were excluded. Internal objective agreement is not an independent correctness proof; current-source proof replay belongs to the separate native-validation evidence.

Preflight logs print knob names but not values. Their names, LP-LP mode, seed, thread count and time limit are checked directly; values are linked by the frozen plan and runner and independently printed and checked in each timing log. Saved pin loader evidence resolves `libhighs` inside the private pin. The audit reads files only and launches no build or solver.

Run `python3 research/lp-lp-cuts/scripts/audit_slack_clause_cglp_holdout.py` to regenerate this report and artifacts. Evidence: [audit JSON](../results/slack_clause_cglp_holdout_audit/independent-holdout-audit.json), [all 42 outcomes](../results/slack_clause_cglp_holdout_audit/all-holdout-cases.tsv), [first delivered sources](../results/slack_clause_cglp_holdout_audit/first-delivered-source-prefixes.json). The frozen plan, saved preflights and pin provenance are in [`high7_slack_clause_cglp_holdout`](../results/high7_slack_clause_cglp_holdout).
