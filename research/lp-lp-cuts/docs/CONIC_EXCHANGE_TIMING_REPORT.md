# Conic follower exchange: complete three-seed OR15 timing evidence

Conic exchange has useful but mixed effects on this complete cohort. Across seeds 0–2, conic alone and control each solve **14/15** case/seed pairs; conic gains `_7` at seed 0 and loses it at seed 1. Its 13 common solves are 11 faster and two slower, with candidate/control shifted geometric mean ratios **0.921076 / 0.921459** at shifts 1 / 10. Conic plus radial solves **13/15**, versus 14/15 control and 13/15 radial alone. Faster common-subset averages coexist with lost solves, including `_7` failures in both repeat seeds. This supports keeping conic exchange default-off while investigating its selective benefit; it does not establish automatic activation for 15-resource packing.

## Scope and independent integrity audit

The original seed-0 screen contains four arms on all five `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases: control, radial, conic, and conic plus radial. Seeds 1 and 2 repeat **all four arms on all five cases**, including the seed-0 conic `_6` regression. Every run uses a 300-second instance limit including preparation/certification, three concurrent single-thread jobs and sequential configurations. The repeat was motivated by the initial mixed whole-cohort benefit; the report retains the full repeat population and every regression.

All 12 runs use source `76c20bb6ee8ca0b3c571e9967b83e96c88a2bd37` and `/home/tkleinert/bench-pins/lp-conic-exchange-76c20bb6e/highs-bilevel`. The source sidecar records Release validation; saved validation logs end with **221/221** bilevel tests and **4/4** focused conic LP/MIP controls passing. The embedded executable build hash predates this source commit. The immutable executable SHA-256 is `1d3d7e588c50ec7562d3d941c220efaf0a8934ad9aa097c939ae2cd5a20e7922`; its private library hash is `61c4c853246d7c6494b8a4cbdf1dbf32c110d32a0765b9d4c272f44a561883b7`.

This audit independently rehashed all **seven** pin-manifest files and both campaigns' input manifests: the same 70 OR35 and ten OR15 files, all unchanged. Forced `LD_LIBRARY_PATH` and `ldd` resolve the private pinned library. All **60/60** expected logs have completion and load footers; final raw statuses, exit codes and solver `Timing` values agree with the saved analyses. All **72/72** actual-configuration known-objective preflights pass (24 original, 48 repeat). Both analyses report zero run/status/reference and all-pair flags. These checks support internal consistency and the known-objective smoke controls; they are not an independent proof of every benchmark optimum.

Read-only queries of the actual evaluation database returned **374 distinct labels across 331 result directories**; the live database contains 282 labels across 239 directories. All 282 live labels are present in the task database, with zero missing labels. Multi-arm result directories explain the label/directory denominator difference. Both campaigns' finalization markers report complete finalization and preserved live history. This audit makes no database, dashboard or solver changes.

The original [analysis](../results/or15_conic/analysis.json), [plan](../results/or15_conic/or15-conic-plan.json) and [integrity record](../results/or15_conic/integrity.json), plus the repeat [analysis](../results/or15_conic_repeat/analysis.json), [plan](../results/or15_conic_repeat/or15-conic-repeat-plan.json) and [integrity record](../results/or15_conic_repeat/integrity.json), retain the run-level evidence. The combined [machine-readable audit and statistics](../results/or15_conic_combined/combined-analysis.json) and [all 60 cases as TSV](../results/or15_conic_combined/all-cases.tsv) contain the exact paired denominators, every gained/lost pair, complete regression lists, root bounds and mechanism counters.

## Complete paired performance

Each observation is a **case/seed pair**, so the pooled denominator is 15, not 15 distinct instances. Common means use only pairs solved by both compared arms. Ratios are candidate/comparator; below one favors the candidate. `Optimal` uses the solver's 0.01% relative gap tolerance. Capped means retain all planned pairs, using `min(300, recorded seconds)` for each observation, including timeouts. They describe consumed budget; they do not turn a timeout into a completed solve or estimate eventual solve time. Both shifts are reported as **shift 1 / shift 10**.

| Candidate / comparator | Solves comparator → candidate | Common | Common faster / slower | Common ratio 1 / 10 | All-15 capped ratio 1 / 10 |
|---|---|---:|---|---|---|
| conic / control | 14/15 → 14/15 | 13 | 11 / 2 | 0.921076 / 0.921459 | 0.934580 / 0.935197 |
| conic-radial / radial | 13/15 → 13/15 | 11 | 9 / 2 | 0.903149 / 0.902056 | 0.897987 / 0.897521 |
| conic-radial / control | 14/15 → 13/15 | 12 | 9 / 3 | 0.924816 / 0.925376 | 0.938678 / 0.939447 |
| radial / control | 14/15 → 13/15 | 12 | 7 / 5 | 0.989837 / 0.990924 | 1.045313 / 1.046713 |

All gained and lost pairs in the three conic comparisons:

- **Conic / control:** gains seed-0 `_7` (300 seconds, 0.0115% gap → 292.13 seconds); loses seed-1 `_7` (276.95 seconds → 300 seconds, 0.0839% gap).
- **Combined / radial:** gains seed-1 `_6` (300 seconds, 1.98% gap → 162.37 seconds) and `_9` (300 seconds, 0.901% gap → 295.63 seconds); loses seed-1 `_7` (292.50 seconds → 300 seconds, 2.22% gap) and seed-2 `_7` (268.97 seconds → 300 seconds, 3.10% gap).
- **Combined / control:** gains seed-0 `_7` (300 seconds → 272.35 seconds); loses seed-1 `_7` (276.95 seconds → 300 seconds, 2.22% gap) and seed-2 `_7` (298.55 seconds → 300 seconds, 3.10% gap).

Radial alone gains seed-0 `_7` and loses seed-1 `_6` and `_9` against control. Its favorable common ratio is paired with an unfavorable all-15 capped ratio and one fewer solve, so it cannot be treated as a uniformly better comparator.

| Seed | Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | All-five capped ratio 1 / 10 |
|---:|---|---|---:|---|---|---|
| 0 | conic / control | 4/5 → 5/5 | 4 | 3 / 1 | 0.973837 / 0.974596 | 0.973827 / 0.974464 |
| 1 | conic / control | 5/5 → 4/5 | 4 | 3 / 1 | 0.831739 / 0.832093 | 0.876960 / 0.878055 |
| 2 | conic / control | 5/5 → 5/5 | 5 | 5 / 0 | 0.955871 / 0.956166 | 0.955871 / 0.956166 |
| 0 | conic-radial / radial | 5/5 → 5/5 | 5 | 4 / 1 | 0.934215 / 0.933302 | 0.934215 / 0.933302 |
| 1 | conic-radial / radial | 3/5 → 4/5 | 2 | 2 / 0 | 0.871002 / 0.870586 | 0.838788 / 0.839345 |
| 2 | conic-radial / radial | 5/5 → 4/5 | 4 | 3 / 1 | 0.881572 / 0.879712 | 0.924135 / 0.923413 |
| 0 | conic-radial / control | 4/5 → 5/5 | 4 | 3 / 1 | 0.936700 / 0.936879 | 0.930851 / 0.930957 |
| 1 | conic-radial / control | 5/5 → 4/5 | 4 | 3 / 1 | 0.898077 / 0.899662 | 0.932445 / 0.934278 |
| 2 | conic-radial / control | 5/5 → 4/5 | 4 | 3 / 1 | 0.940289 / 0.940335 | 0.952898 / 0.953249 |

The initial conic-alone gained solve does not repeat at seed 1. The combined arm's initial 5/5 coverage also does not repeat: both repeat seeds lose `_7`. Conic alone still improves `_10` and `_5` in all three seeds; the method therefore has a more favorable localized signal than its solve-count tie alone suggests. Those cases are identified by observed outcomes, and this cohort provides no pre-solve coefficient rule that safely selects only the gains.

## Every case and every regression

Seconds are end-to-end solver `Timing`; `TL` means a completed 300-second limit. The complete four-arm results are preserved below.

| Seed | Case suffix | Control | Radial | Conic | Conic + radial |
|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 142.13 | 131.52 | 134.34 | 130.87 |
| 0 | 5 | 140.49 | 111.98 | 117.01 | 125.03 |
| 0 | 6 | 160.47 | 207.92 | 187.73 | 163.83 |
| 0 | 7 | 300.00 TL | 289.13 | 292.13 | 272.35 |
| 0 | 9 | 194.27 | 207.02 | 189.65 | 178.75 |
| 1 | 10 | 152.65 | 137.25 | 143.08 | 134.20 |
| 1 | 5 | 229.42 | 179.89 | 126.93 | 139.59 |
| 1 | 6 | 198.70 | 300.00 TL | 177.03 | 162.37 |
| 1 | 7 | 276.95 | 292.50 | 300.00 TL | 300.00 TL |
| 1 | 9 | 198.81 | 300.00 TL | 205.89 | 295.63 |
| 2 | 10 | 166.51 | 147.07 | 156.63 | 127.57 |
| 2 | 5 | 126.05 | 109.92 | 117.16 | 135.83 |
| 2 | 6 | 178.39 | 229.41 | 171.97 | 171.27 |
| 2 | 7 | 298.55 | 268.97 | 291.67 | 300.00 TL |
| 2 | 9 | 195.61 | 255.33 | 189.53 | 192.91 |

All common-solved conic regressions are explicit: conic/control seed-0 `_6` **160.47→187.73** and seed-1 `_9` **198.81→205.89**; combined/radial seed-0 `_5` **111.98→125.03** and seed-2 `_5` **109.92→135.83**; combined/control seed-0 `_6` **160.47→163.83**, seed-1 `_9` **198.81→295.63**, and seed-2 `_5` **126.05→135.83**. The lost `_7` solves listed above are additional regressions and remain in all capped statistics. No outcome is excluded because it is slow or fails to solve.

Per-instance three-seed statistics make the heterogeneous effects visible. `Common` is out of three paired seeds. In particular, combined/control `_7` has **zero common solved seeds**: the near-one capped ratio does not represent an equivalent solved outcome.

| Case suffix | Candidate / comparator | Solves comparator → candidate | Common | Common ratio 1 / 10 | All-three capped ratio 1 / 10 |
|---:|---|---|---:|---|---|
| 10 | conic / control | 3/3 → 3/3 | 3 | 0.941049 / 0.941049 | 0.941049 / 0.941049 |
| 5 | conic / control | 3/3 → 3/3 | 3 | 0.753640 / 0.752385 | 0.753640 / 0.752385 |
| 6 | conic / control | 3/3 → 3/3 | 3 | 1.001573 / 1.001424 | 1.001573 / 1.001424 |
| 7 | conic / control | 2/3 → 2/3 | 1 | 0.976955 / 0.976955 | 1.010064 / 1.010046 |
| 9 | conic / control | 3/3 → 3/3 | 3 | 0.993143 / 0.993174 | 0.993143 / 0.993174 |
| 10 | conic-radial / radial | 3/3 → 3/3 | 3 | 0.945007 / 0.944960 | 0.945007 / 0.944960 |
| 5 | conic-radial / radial | 3/3 → 3/3 | 3 | 1.022826 / 1.021276 | 1.022826 / 1.021276 |
| 6 | conic-radial / radial | 2/3 → 3/3 | 2 | 0.766975 / 0.766948 | 0.682805 / 0.682530 |
| 7 | conic-radial / radial | 3/3 → 1/3 | 1 | 0.941964 / 0.941964 | 1.025218 / 1.025228 |
| 9 | conic-radial / radial | 2/3 → 3/3 | 2 | 0.807671 / 0.807532 | 0.863107 / 0.863566 |
| 10 | conic-radial / control | 3/3 → 3/3 | 3 | 0.852775 / 0.852689 | 0.852775 / 0.852689 |
| 5 | conic-radial / control | 3/3 → 3/3 | 3 | 0.835470 / 0.834095 | 0.835470 / 0.834095 |
| 6 | conic-radial / control | 3/3 → 3/3 | 3 | 0.928676 / 0.928521 | 0.928676 / 0.928521 |
| 7 | conic-radial / control | 2/3 → 1/3 | 0 | n/a / n/a | 0.996041 / 0.996052 |
| 9 | conic-radial / control | 3/3 → 3/3 | 3 | 1.105142 / 1.106169 | 1.105142 / 1.106169 |

| Seed | Case suffix | Control nodes | Radial nodes | Conic nodes | Conic + radial nodes |
|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 218,093 | 230,430 | 226,355 | 226,201 |
| 0 | 5 | 239,792 | 214,492 | 199,256 | 218,946 |
| 0 | 6 | 290,494 | 387,706 | 305,696 | 296,694 |
| 0 | 7 | 530,427 | 559,169 | 515,562 | 524,861 |
| 0 | 9 | 322,138 | 401,652 | 305,303 | 316,818 |
| 1 | 10 | 241,890 | 246,405 | 202,587 | 229,946 |
| 1 | 5 | 399,000 | 350,929 | 220,704 | 250,136 |
| 1 | 6 | 363,862 | 562,625 | 287,590 | 301,971 |
| 1 | 7 | 482,683 | 579,521 | 472,990 | 542,019 |
| 1 | 9 | 337,438 | 577,174 | 348,124 | 550,828 |
| 2 | 10 | 278,360 | 266,363 | 252,260 | 217,547 |
| 2 | 5 | 225,138 | 199,596 | 205,628 | 237,096 |
| 2 | 6 | 313,873 | 408,900 | 301,541 | 303,981 |
| 2 | 7 | 546,310 | 534,313 | 509,465 | 568,322 |
| 2 | 9 | 317,010 | 469,841 | 331,804 | 355,218 |

## Mechanism, scope and limits

The frozen pin implements **unit conic exchange conflicts**, not the subsequently developed rank-three child. For a selected receiver, a nonnegative combination of donor resource vectors covers the receiver's resource vector at strictly smaller profit. If the receiver has cap slack and all selected donors are positive, a sufficiently small feasible continuous exchange improves follower profit, contradicting follower optimality. Thus the receiver cap must be tight or at least one donor must be zero. Unit boxes convert this disjunction into an exact ±1 primal row. Arbitrary LP selector weights are guidance; outward resource-residual and strict-profit checks certify each support before delivery. Leader budget rows do not enter this follower-improvement proof.

`HBS_CONIC_EXCHANGE_CUTS=1` enables conic arms with a shared five-second allowance, at most three rounds and 20 total delivered rows; radial arms explicitly enable the early uniform radial floor. Critical/vector parents, cached primal, direct price mixing, auxiliary simplex mixing and the other experimental producers are zero. The recorded inactive vector child allowance does not enable vector preparation. No cached primal submission or main branching-policy change occurs. Continuous follower/target and unit-gate/layout guards restrict the method; integer followers and unsupported MIP-LP targets are refused. Defaults remain unchanged.

Every one of the 30 enabled logs matches, certifies and delivers at least one conic row. Conic alone delivers **163 rows**, with 44 rounds/probes/captures, 963 selector LP solves and 23,444 reported direct iterations. Combined delivers **271 conic rows**, with 41 rounds/probes/captures, 1,224 selector LP solves and 16,998 direct iterations; it also adds one independently certified 16/16-branch radial floor per run. All accepted capture sources are `annotated-root-joint-primal`. Reported selector iterations omit some nested probe work and are not the complete preparation effort; the shared wall/user allowance covers that work.

| Seed | Case suffix | Conic rows alone / combined | Rounds alone / combined | Producer seconds alone / combined |
|---:|---:|---|---|---|
| 0 | 10 | 10 / 15 | 3 / 3 | 0.1038 / 0.1009 |
| 0 | 5 | 11 / 20 | 3 / 3 | 0.1081 / 0.1017 |
| 0 | 6 | 11 / 19 | 3 / 3 | 0.1068 / 0.1018 |
| 0 | 7 | 12 / 20 | 3 / 2 | 0.1050 / 0.0643 |
| 0 | 9 | 12 / 20 | 3 / 3 | 0.1069 / 0.0916 |
| 1 | 10 | 14 / 20 | 3 / 3 | 0.1030 / 0.0922 |
| 1 | 5 | 7 / 10 | 3 / 3 | 0.1026 / 0.1003 |
| 1 | 6 | 8 / 9 | 3 / 3 | 0.1060 / 0.1002 |
| 1 | 7 | 14 / 20 | 3 / 2 | 0.1135 / 0.0651 |
| 1 | 9 | 11 / 20 | 3 / 2 | 0.1021 / 0.0665 |
| 2 | 10 | 16 / 19 | 3 / 3 | 0.1058 / 0.1014 |
| 2 | 5 | 11 / 19 | 3 / 3 | 0.1065 / 0.1011 |
| 2 | 6 | 15 / 20 | 3 / 3 | 0.1055 / 0.0991 |
| 2 | 7 | 1 / 20 | 2 / 3 | 0.0827 / 0.0959 |
| 2 | 9 | 10 / 20 | 3 / 2 | 0.1028 / 0.0638 |

Four combined runs reach the 20-row cap after two rounds: seed-0 `_7`, seed-1 `_7` and `_9`, and seed-2 `_9`. Conic-alone seed-2 `_7` stops after two rounds with one delivered row and “no certified violated conic exchange conflict.” Delivered row counts therefore vary materially across seeds, and a high count does not separate wins from regressions. For example, both combined repeat `_7` runs deliver 20 rows but time out, while conic-alone seed-2 `_7` delivers one and solves in 291.67 seconds.

After ordinary root separation, conic alone keeps the printed control objective bounds **17855.6, 18429.9, 17625.8 and 18018.5** on `_10`, `_5`, `_6` and `_7`. On `_9`, control and conic vary between 18282 and 18292.8 across seeds, with the higher value occurring in control seed 1 and conic seed 0; this small ordinary separation difference is not a consistent conic lift. Every combined bound equals radial alone in the same case/seed: **23670.9, 24048.2, 22991.1, 23376.2 and 23555.5**, respectively. The substantial root-bound lift comes from the radial floor; these data establish no consistent additional objective-bound gain from conic rows. Search geometry and node counts can nevertheless change.

Start/end one-minute load snapshots span 1.23–4.35. These snapshots describe the timing environment, not complete CPU accounting or a causal explanation for any regression. Repeated seeds use the same immutable pin and matched budgets, but they are three algorithmic seeds in sequential campaigns, not repeated measurements of identical search paths.

The complete evidence supports a promising exploratory **conic-alone** signal, especially `_10` and `_5`, alongside an unresolved `_7` reliability loss. Adding radial exchanges one set of failures for another and reduces coverage relative to control. Retain default-off status, keep the full measured negative cases in future screens, and evaluate any stronger separator or selection policy on a newly predefined cohort. These measurements do not establish automatic coverage of the whole 15-resource family.
