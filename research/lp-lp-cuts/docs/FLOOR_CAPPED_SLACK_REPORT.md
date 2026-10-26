# Seven-case floor-capped slack screen

The refinement is mathematically stronger but this seed-0 screen does not
support enabling it. Capped versus plain slack-plus-radial solves all seven
cases in both arms, with shifted geometric mean ratios 1.067531 / 1.069558
at shifts 1 / 10: about 7% slower. Three cases improve and four regress.

All 21 planned logs and 18 actual-configuration known-optimum preflights pass
coverage, configuration, source/input hash, status/reference and pair audits.
The immutable executable and private library are from `c47c6abcf`. Each case
has 300 seconds including all preparation, at most three concurrent jobs and
one solver thread. Configurations run sequentially. Branching is unchanged.

The all-off control solves six cases; both plain and capped bundles solve
seven, gaining OR_7. The control times out at 300 seconds and 0.0405% gap;
plain takes 192.86 seconds and capped takes 259.68. On the six common solves,
capped/control ratios are 1.097030 / 1.090243, with two faster and four slower.
These are common-set ratios, not an all-seven improvement claim.

| Case | Off | Plain slack + radial | Capped slack + radial |
|---|---:|---:|---:|
| OR_10 | 142.68 | 138.37 | 130.10 |
| OR_5 | 140.55 | 135.10 | 132.25 |
| OR_6 | 160.94 | 174.64 | 220.44 |
| OR_7 | 300 TL | 192.86 | 259.68 |
| OR_9 | 194.18 | 176.70 | 196.77 |
| pb6.dat-50 | 25.66 | 31.89 | 33.16 |
| sento1.dat-50 | 77.67 | 101.57 | 88.47 |

OR abbreviations denote `OR30x100-0.50_<suffix>.dat-50`. All regressions and
inactive cases are retained. Every capped case uses tightened residual caps
on all 15 resources and delivers ten capped rows, except pb6 with eight.
No additional LP is introduced for cap computation. Stronger rows can change
later probe geometry and the eventual search trajectory; strength alone does
not imply a runtime benefit.

[Complete analysis](../results/high7_floor_cap/analysis.json),
[all per-case results](../results/high7_floor_cap/per-instance-table.md),
[predefined plan](../results/high7_floor_cap/high7-floor-cap-plan.json), and
[native validation](../results/floor_cap_native_validation/summary.json).
The campaign is finalized in the evaluation repository with live history
preserved (424 labels, 381 distinct directories). This remains an exploratory
single-seed negative/mixed result; automatic release stays disabled.
