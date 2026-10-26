# High-resource IMKP extension and complete seven-model static profile

The generic static bundle release remains **off**. The two newly admitted IMKP models solve in every arm, but the bundle is slower than control on five of six pairs, with pooled shifted geometric mean ratios **1.202479 / 1.210028** at shifts 1 / 10. The complete seven-model class still has a small favorable mean (**0.979423 / 0.974967**, 21/21 solved in both arms), yet **12 of 21 pairs regress** and both IMKP models regress in their three-seed aggregate. The earlier OR-subset improvement (**0.903251 / 0.902917**) remains valid. It does not justify automatic release of the unchanged broader class in the presence of these repeated harms.

## Scope and complete eligibility

The [complete native census](../results/conic_automatic_policy/native-census-report.md) loads all **264** selected models and records **73** strict packing admissions, each independently verified exactly. The proposed high-resource LP-LP rule admits **seven**: the five OR15 models plus `pb6.dat-50` and `sento1.dat-50`. The original class remains strict native packing structure with `1<=items<=128`, `6<=resources<=32` and `2<=leader_budgets<=64`. All seven have 15 follower resources and 15 leader budgets; their item counts are 100, 40 and 60. The lower item bound remains one, so the 40- and 60-item members remain in the measured population. Family names, filenames and observed timing do not alter admission.

The IMKP extension measures control, radial alone and the static bundle on **both models at seeds 0, 1 and 2**: 18 completed timing records and 54 actual-configuration known-objective preflights. Combining this with the preserved OR archive gives **143 static records and 204 preflights**. The main all-seven bundle/control comparison uses **21 matched case/seed pairs**, not all 143 archive records. The additional OR unit-budget, plain-slack and seed-0 rank records remain diagnostic evidence, not extra bundle observations.

The bundle is the same static slack + radial profile used in the OR repeats: the conic parent and slack child enabled, rank disabled, at most ten unit and ten slack rows within the shared 20-conic-row allowance, plus one early radial objective floor. Control disables all these producers; radial enables only that floor. Critical/vector bounds and cached primal are disabled. The IMKP plan explicitly sets global MENU to zero; its omission/default-zero in the older OR plans is equivalent for this same source pin. This screen adds no cached primal and changes no main branching rule.

All runs use immutable source `417c94880bb618baa185df01ceb88065ac29581a`, `/home/tkleinert/bench-pins/lp-slack-conic-417c94880/highs-bilevel`, a 300-second limit including all preparation/certification, three concurrent single-thread jobs and sequential configurations. The original [OR repeat report](SLACK_EXCHANGE_REPEAT_REPORT.md), [IMKP plan](../results/imkp_conic_high/imkp-conic-high-plan.json) and [IMKP analysis](../results/imkp_conic_high/analysis.json) retain their separate scopes. Detect-only census provenance and the newer MENU experiment are separate from this frozen static benchmark pin.

## Independent correctness and bookkeeping audit

This audit rereads all **143** raw statuses, exit codes, objective bounds, gaps, final solver `Timing` values, producer counters and completion/load markers. Every value agrees with the archived records. All **204** raw known-objective preflight results pass; saved status/reference/all-pair flags are zero. The 63 canonical within-seed model/arm comparisons also pass primal-versus-dual checks at the standard 1e-4 relative tolerance. Reference intervals for the two new models are the preserved native LP-LP brackets, not substituted MIP or `.dat-0` values:

| Model | Recorded reference lower | Recorded reference upper |
|---|---:|---:|
| pb6.dat-50 | 667.908277775 | 667.968889102 |
| sento1.dat-50 | 1086.80623343 | 1086.91423061 |

All seven pin-manifest hashes match. Every archived input manifest rehashes successfully: **84 unique model/auxiliary files** across the OR and IMKP inputs. The recorded pin privately resolves its library; the source/args/thread/job/limit and canonical environment profiles match across both cohorts. All nine IMKP runs are finalized, with 18 tracked logs. Read-only database queries return **413 labels across 370 directories**; every one of the 282 live labels across 239 directories is preserved, and all 34 static run labels are present.

The separate six-arm, seven-model MENU campaign is in progress. At audit time 3 of its directories have been created but remain unfinalized; none contributes a timing, preflight or database result to this report. The audit performs no solves, builds, Git mutations or database/dashboard changes.

The [combined JSON](../results/conic_high_all7/combined-analysis.json), [all 143 static records](../results/conic_high_all7/all-static-records.tsv) and [all 21 bundle/control pairs](../results/conic_high_all7/all7-bundle-control.tsv) retain exact scopes, denominators, references, statuses, nodes, root bounds, counters and regression lists.

## All IMKP timings, gaps and node counts

All 18 IMKP runs finish Optimal at the solver's 0.01% relative gap tolerance. There are no gained or lost solves between its arms. Each timing cell gives seconds followed by the final gap.

| Seed | Model | Control seconds (gap) | Radial seconds (gap) | Bundle seconds (gap) | Nodes control / radial / bundle |
|---:|---|---:|---:|---:|---|
| 0 | pb6.dat-50 | 25.42 (0.00656%) | 34.09 (0.00973%) | 31.43 (0.00896%) | 72,072 / 89,999 / 81,578 |
| 0 | sento1.dat-50 | 76.99 (0.00994%) | 87.82 (0.00981%) | 100.00 (0.00994%) | 137,919 / 153,215 / 167,062 |
| 1 | pb6.dat-50 | 32.26 (0.00977%) | 29.29 (0.00966%) | 29.31 (0.00966%) | 84,129 / 79,151 / 79,151 |
| 1 | sento1.dat-50 | 75.83 (0.00996%) | 92.61 (0.00999%) | 105.66 (0.00994%) | 137,881 / 160,708 / 174,083 |
| 2 | pb6.dat-50 | 26.66 (0.00963%) | 33.13 (0.00948%) | 28.43 (0.00911%) | 70,788 / 87,243 / 72,670 |
| 2 | sento1.dat-50 | 71.83 (0.00989%) | 103.93 (0.00993%) | 99.70 (0.00943%) | 139,745 / 184,720 / 158,983 |

Bundle/control regressions are `pb6` seed 0 **25.42→31.43**, seed 2 **26.66→28.43**, and all three `sento1` pairs: **76.99→100.00**, **75.83→105.66**, **71.83→99.70**. The only win is `pb6` seed 1, **32.26→29.31**. Radial alone is also slower on five of six pairs and is virtually tied with the bundle in its pooled comparison. Therefore the negative extension is not explained solely by slack-row preparation overhead.

## Full class, subsets and per-model results

Ratios are candidate/comparator; below one favors the candidate. Common means use only pairs solved in both arms. Capped means retain every planned pair at `min(300, recorded seconds)`; a timeout remains unsolved. Both ratio columns show **shift 1 / shift 10**. Each model/seed observation receives equal weight; family labels define reporting subsets only.

| Scope | Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | Capped ratio 1 / 10 |
|---|---|---|---:|---|---|---|
| or5 | static bundle / control | 15/15 → 15/15 | 15 | 8 / 7 | 0.903251 / 0.902917 | 0.903251 / 0.902917 |
| or5 | radial / control | 15/15 → 13/15 | 13 | 8 / 5 | 0.987651 / 0.988621 | 1.046489 / 1.047904 |
| or5 | static bundle / radial | 13/15 → 15/15 | 13 | 8 / 5 | 0.898251 / 0.896902 | 0.863125 / 0.861642 |
| imkp2 | static bundle / control | 6/6 → 6/6 | 6 | 1 / 5 | 1.202479 / 1.210028 | 1.202479 / 1.210028 |
| imkp2 | radial / control | 6/6 → 6/6 | 6 | 1 / 5 | 1.204208 / 1.204784 | 1.204208 / 1.204784 |
| imkp2 | static bundle / radial | 6/6 → 6/6 | 6 | 3 / 3 | 0.998565 / 1.004352 | 0.998565 / 1.004352 |
| all7 | static bundle / control | 21/21 → 21/21 | 21 | 9 / 12 | 0.979423 / 0.974967 | 0.979423 / 0.974967 |
| all7 | radial / control | 21/21 → 19/21 | 19 | 9 / 10 | 1.050720 / 1.046134 | 1.088702 / 1.085447 |
| all7 | static bundle / radial | 19/21 → 21/21 | 19 | 11 / 8 | 0.928624 / 0.927883 | 0.899624 / 0.898217 |

The full-class bundle and control both solve **21/21**, with no gained or lost solve. Bundle/radial gains only the two already-recorded OR seed-1 cases `_6` and `_9`; no new IMKP gained solve occurs. Radial alone loses those two OR solves against control. Its all-class common mean is slower and its capped mean is worse still.

| Seed | Bundle/control scope | Solves control → bundle | Faster / slower | Ratio 1 / 10 |
|---:|---|---|---|---|
| 0 | or5 | 5/5 → 5/5 | 4 / 1 | 0.895042 / 0.893971 |
| 0 | imkp2 | 2/2 → 2/2 | 0 / 2 | 1.266681 / 1.263673 |
| 0 | all7 | 7/7 → 7/7 | 4 / 3 | 0.987450 / 0.978925 |
| 1 | or5 | 5/5 → 5/5 | 1 / 4 | 0.907638 / 0.908657 |
| 1 | imkp2 | 2/2 → 2/2 | 1 / 1 | 1.127297 / 1.143400 |
| 1 | all7 | 7/7 → 7/7 | 2 / 5 | 0.965089 / 0.965395 |
| 2 | or5 | 5/5 → 5/5 | 3 / 2 | 0.907122 / 0.906117 |
| 2 | imkp2 | 2/2 → 2/2 | 0 / 2 | 1.217762 / 1.226881 |
| 2 | all7 | 7/7 → 7/7 | 3 / 4 | 0.985902 / 0.980722 |

The IMKP bundle/control mean is worse at every seed. The all-seven mean remains modestly favorable because the OR subset's improvement outweighs those regressions in this particular aggregate. That arithmetic must not be presented as a uniformly beneficial structural class.

| Model | Items | Solves control → bundle | Faster / slower over seeds | Three-seed ratio 1 / 10 |
|---|---:|---|---|---|
| OR30x100-0.50_10.dat-50 | 100 | 3/3 → 3/3 | 2 / 1 | 0.955854 / 0.955921 |
| OR30x100-0.50_5.dat-50 | 100 | 3/3 → 3/3 | 2 / 1 | 0.821579 / 0.820210 |
| OR30x100-0.50_6.dat-50 | 100 | 3/3 → 3/3 | 1 / 2 | 1.018924 / 1.018845 |
| OR30x100-0.50_7.dat-50 | 100 | 3/3 → 3/3 | 2 / 1 | 0.772312 / 0.772813 |
| OR30x100-0.50_9.dat-50 | 100 | 3/3 → 3/3 | 1 / 2 | 0.972996 / 0.973078 |
| pb6.dat-50 | 40 | 3/3 → 3/3 | 1 / 2 | 1.061891 / 1.060820 |
| sento1.dat-50 | 60 | 3/3 → 3/3 | 0 / 3 | 1.359379 / 1.359354 |

Both new eligible members are negative in aggregate: about **6.2%** slower on `pb6` and **35.9%** slower on `sento1` at shift 1. `sento1` regresses in every paired seed. The OR `_6` aggregate is also slower, while the other four OR per-model averages improve. These differences establish heterogeneity within the original rule; they do not supply a validated replacement rule based on item count or family.

## Every seven-model bundle/control pair

All entries are solved. Positive deltas are regressions; no slow pair is omitted from the aggregate.

| Seed | Model | Control seconds | Bundle seconds | Delta seconds | Outcome |
|---:|---|---:|---:|---:|---|
| 0 | OR30x100-0.50_10.dat-50 | 141.84 | 136.62 | -5.22 | faster |
| 0 | OR30x100-0.50_5.dat-50 | 139.67 | 134.34 | -5.33 | faster |
| 0 | OR30x100-0.50_6.dat-50 | 160.62 | 172.88 | +12.26 | slower |
| 0 | OR30x100-0.50_7.dat-50 | 297.62 | 191.86 | -105.76 | faster |
| 0 | OR30x100-0.50_9.dat-50 | 195.74 | 175.03 | -20.71 | faster |
| 0 | pb6.dat-50 | 25.42 | 31.43 | +6.01 | slower |
| 0 | sento1.dat-50 | 76.99 | 100.00 | +23.01 | slower |
| 1 | OR30x100-0.50_10.dat-50 | 151.23 | 163.36 | +12.13 | slower |
| 1 | OR30x100-0.50_5.dat-50 | 229.42 | 119.96 | -109.46 | faster |
| 1 | OR30x100-0.50_6.dat-50 | 196.88 | 197.47 | +0.59 | slower |
| 1 | OR30x100-0.50_7.dat-50 | 276.65 | 292.58 | +15.93 | slower |
| 1 | OR30x100-0.50_9.dat-50 | 196.90 | 202.30 | +5.40 | slower |
| 1 | pb6.dat-50 | 32.26 | 29.31 | -2.95 | faster |
| 1 | sento1.dat-50 | 75.83 | 105.66 | +29.83 | slower |
| 2 | OR30x100-0.50_10.dat-50 | 165.76 | 139.13 | -26.63 | faster |
| 2 | OR30x100-0.50_5.dat-50 | 124.68 | 137.56 | +12.88 | slower |
| 2 | OR30x100-0.50_6.dat-50 | 177.33 | 173.77 | -3.56 | faster |
| 2 | OR30x100-0.50_7.dat-50 | 296.33 | 200.18 | -96.15 | faster |
| 2 | OR30x100-0.50_9.dat-50 | 194.60 | 195.11 | +0.51 | slower |
| 2 | pb6.dat-50 | 26.66 | 28.43 | +1.77 | slower |
| 2 | sento1.dat-50 | 71.83 | 99.70 | +27.87 | slower |

## Mechanism and observed root bounds

Both new models match the coefficient detector and every enabled radial call certifies all 16/16 branches. Each radial or bundle run adds one early objective floor, with `automatic_exact=0`. Every bundle capture source is `annotated-root-joint-primal`, yet installed conic rows range from **zero to 20**:

| Seed | Model | Unit / slack rows | Mining / certified supports | Rounds / probes / captures | Selector LPs | Direct iterations | Conic preparation seconds |
|---:|---|---|---|---|---:|---:|---:|
| 0 | pb6.dat-50 | 5 / 8 | 1154 / 25 | 3 / 3 / 3 | 80 | 592 | 0.043455 |
| 0 | sento1.dat-50 | 10 / 10 | 36 / 10 | 1 / 1 / 1 | 18 | 192 | 0.019329 |
| 1 | pb6.dat-50 | 0 / 0 | 356 / 0 | 1 / 1 / 1 | 48 | 290 | 0.018327 |
| 1 | sento1.dat-50 | 10 / 10 | 25 / 11 | 2 / 2 / 2 | 25 | 407 | 0.038156 |
| 2 | pb6.dat-50 | 6 / 4 | 1213 / 31 | 3 / 3 / 3 | 100 | 669 | 0.049265 |
| 2 | sento1.dat-50 | 10 / 10 | 35 / 10 | 1 / 1 / 1 | 22 | 197 | 0.019445 |

The bundle delivers **41 unit plus 42 slack rows** across the six IMKP runs. On `pb6` seed 1 it delivers none: its 79,151-node count exactly matches radial alone, with 29.31 versus 29.29 seconds. Thus the bundle's sole IMKP win over control does not demonstrate a benefit from an installed conic row. Preparation remains small (under 0.05 seconds of reported conic work), while node/search changes accompany the much larger timing effects. Reported direct iterations omit some nested probe work; total solver seconds include preparation.

| Model | Certified radial floor | Control first-root bound | Radial first-root bound | Bundle first-root bound |
|---|---:|---:|---:|---:|
| pb6.dat-50 | 278.155 | 528.109 | 528.109 | 528.109 |
| sento1.dat-50 | 528.148 | 891.538 | 891.538 | 891.538 |

These printed bounds are unchanged in all three seeds. The radial floor lies below the ordinary first-root bound on both models, and the conic bundle adds no printed objective-bound lift. Valid certificates and successful delivery therefore do not establish useful search improvement. Start/end one-minute IMKP load snapshots span 1.03–1.71; these are environmental observations, not an explanation that removes the regressions.

## Release decision

Keep the **generic automatic static profile off** under the unchanged seven-model rule. The OR results remain a valid positive subset observation; the newly discovered and fully measured IMKP members are a repeatable negative extension. The slight pooled seven-model mean improvement does not erase the 12 slower pairs or justify hiding smaller eligible members behind an outcome-derived lower size cutoff. No member is removed here.

Any later profile or structural discriminator needs its own complete evidence. The pending MENU experiment changes delivery and remains a separate question; its unfinished results cannot retroactively rescue or replace this static result.
