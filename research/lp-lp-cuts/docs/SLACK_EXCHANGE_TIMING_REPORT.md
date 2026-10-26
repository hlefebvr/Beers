# Slack-assisted conic exchange: complete seed-0 screen and budget controls

Slack plus radial solves 5/5 versus 5/5 control, with shift-1/10 ratios 0.895042 / 0.893971. Against the matching ten-unit-row radial baseline it gains `_10` with no lost solve and ratios 0.922944 / 0.921236 on four common solves. Against unit20 plus radial, both solve 5/5 and the ratios are 0.963916 / 0.962687. The combined arm remains promising after the unit-budget controls, but it is single-seed evidence and needs the predefined repeats. Slack without radial solves **4/5 versus 5/5 unit10**, losing `_7`. No automatic 15-resource activation is supported.

## Complete scope and independently checked integrity

This report combines the six-arm native screen (30 logs/36 preflights), the predeclared unit10 ablation (five logs/six preflights), and both complete matching radial unit-budget controls (ten logs/12 preflights): **45 logs and 54 actual-configuration known-objective preflights**. Every arm includes all five `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases, seed 0, 300 seconds including preparation/certification, three concurrent single-thread jobs and sequential configurations. No case or regression is removed.

All nine arms use source `417c94880bb618baa185df01ceb88065ac29581a` and the immutable executable/private-library pin `/home/tkleinert/bench-pins/lp-slack-conic-417c94880/highs-bilevel`. Its sidecar identifies validated source head `a37dca5ac4162db00829768fdc954e4fa43d27f9`, unchanged native source between build and the recorded pin commit, and an older embedded executable build hash. The archived [native validation](../results/conic_slack_native_validation/) finishes **221/221 bilevel tests and 4/4 focused controls** passing.

This audit independently rehashed all 7 pin-manifest entries and each campaign's complete input manifest (the same 70 OR35 plus ten OR15 files), with no mismatch. Forced `LD_LIBRARY_PATH`/`ldd` resolves the private pinned library. All 45 raw statuses, exit codes, objective bounds, gaps, final solver `Timing` values, producer counters and completion/load footers match the saved records. Objective intervals also satisfy the recorded reference bounds at the standard 1e-4 relative tolerance. All 54 raw preflight objectives/statuses pass; saved run/reference/pair flags are zero. All 36 cross-arm pairs also pass the standard 1e-4 relative primal-versus-dual consistency check. These are consistency and known-objective checks, not independent proofs of every benchmark optimum.

A read-only query at the audit time found **388 task run labels across 345 directories**, versus 282 live labels across 239 directories. Every live label is preserved, with zero missing labels. All three campaigns are finalized. Their external comparator routes intentionally record unit10 and the radial controls in the reverse bookkeeping direction against the earlier slack candidate; the comparisons below consistently use **slack / comparator**. Pin, seed arguments, instance set, limit, jobs and threads match. This audit performs no solves, builds, Git mutations or database/dashboard changes.

Run evidence is retained in the [six-arm analysis](../results/or15_slack_native/analysis.json), [unit10 analysis](../results/or15_slack_unit10/analysis.json) and [radial-controls analysis](../results/or15_slack_radial_controls/analysis.json). The [combined JSON](../results/or15_slack_combined/combined-analysis.json) and [complete 45-record TSV](../results/or15_slack_combined/all-cases.tsv) preserve every status, gap, runtime, node count, root bound and producer counter, plus all comparison denominators and regressions.

## Why both unit budgets are needed

`unit20` is ordinary conic exchange with a 20-row cap; `unit10` caps ordinary conic exchange at ten rows. Slack reserves ten of its shared 20 slots for slack rows, leaving at most ten unit rows. Thus slack/unit20 changes both the separator and unit-row allocation. The predeclared plain unit10 ablation and the two complete radial controls measure the reduced-unit-budget effect separately. The matching ten-row controls do not freeze later captured points or require an identical set of ten unit supports; the comparison measures the whole bounded preparation policy.

Critical/vector bounds and cached primal are explicitly disabled throughout. The inactive 60-second vector child setting does not activate vector work. Conic/rank/slack/radial gates distinguish the stated arms; other experimental producers remain off. The `rank` arm uses the corrected numerical guidance guard in this pin. It is separate from the older `35f939862` rank screen and does not retroactively replace those results.

## Every case and every regression

Times use final end-to-end solver `Timing`. `TL` denotes an unsolved 300-second limit with its terminal gap; every other cell is Optimal at the solver's 0.01% relative gap tolerance.

| Case suffix | Control | Radial | Unit20 | Unit10 | Rank | Slack | Slack + radial |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 141.84 | 131.81 | 134.33 | 134.21 | 141.47 | 135.10 | 136.62 |
| 5 | 139.67 | 111.52 | 116.32 | 121.26 | 141.87 | 122.65 | 134.34 |
| 6 | 160.62 | 206.83 | 187.86 | 170.01 | 170.50 | 167.01 | 172.88 |
| 7 | 297.62 | 289.59 | 290.95 | 296.27 | 290.30 | 300.00 TL (0.213%) | 191.86 |
| 9 | 195.74 | 206.33 | 189.98 | 200.57 | 203.17 | 221.65 | 175.03 |

| Case suffix | Unit20 + radial | Unit10 + radial | Slack + radial |
|---:|---:|---:|---:|
| 10 | 129.97 | 300.00 TL (1.98%) | 136.62 |
| 5 | 125.67 | 116.63 | 134.34 |
| 6 | 163.31 | 168.49 | 172.88 |
| 7 | 269.53 | 277.73 | 191.86 |
| 9 | 177.97 | 196.77 | 175.03 |

Ratios are candidate/comparator, with below one favoring the candidate. Common means use only cases solved in both arms. Capped means retain all five cases at `min(300, recorded seconds)`; a capped timeout remains unsolved. Both ratio columns report **shift 1 / shift 10**.

| Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | Capped all-five ratio 1 / 10 |
|---|---|---:|---|---|---|
| slack / unit10 | 5/5 → 4/5 | 4 | 1 / 3 | 1.025385 / 1.025677 | 1.022803 / 1.022948 |
| slack / unit20 | 5/5 → 4/5 | 4 | 1 / 3 | 1.024106 / 1.024199 | 1.025502 / 1.025570 |
| slack / control | 5/5 → 4/5 | 4 | 2 / 2 | 0.996283 / 0.997149 | 0.998620 / 0.999360 |
| slack + radial / unit10 + radial | 4/5 → 5/5 | 4 | 2 / 2 | 0.922944 / 0.921236 | 0.801287 / 0.799613 |
| slack + radial / unit20 + radial | 5/5 → 5/5 | 5 | 2 / 3 | 0.963916 / 0.962687 | 0.963916 / 0.962687 |
| slack + radial / radial | 5/5 → 5/5 | 5 | 3 / 2 | 0.898550 / 0.896481 | 0.898550 / 0.896481 |
| slack + radial / control | 5/5 → 5/5 | 5 | 4 / 1 | 0.895042 / 0.893971 | 0.895042 / 0.893971 |
| unit10 / unit20 | 5/5 → 5/5 | 5 | 2 / 3 | 1.002638 / 1.002563 | 1.002638 / 1.002563 |
| unit10 + radial / unit20 + radial | 5/5 → 4/5 | 4 | 1 / 3 | 1.022047 / 1.022615 | 1.202960 / 1.203941 |
| rank / unit20 | 5/5 → 5/5 | 5 | 2 / 3 | 1.044521 / 1.043664 | 1.044521 / 1.043664 |

Every gained/lost outcome for the slack comparisons:

- **slack / unit10:** gained none; lost `_7`.
- **slack / unit20:** gained none; lost `_7`.
- **slack / control:** gained none; lost `_7`.
- **slack + radial / unit10 + radial:** gained `_10`; lost none.
- **slack + radial / unit20 + radial:** gained none; lost none.
- **slack + radial / radial:** gained none; lost none.
- **slack + radial / control:** gained none; lost none.

Every slower common solve and lost solve in those comparisons:

- **slack / unit10:** `_10` 134.21→135.10; `_5` 121.26→122.65; `_7` 296.27→300.00 TL (lost solve); `_9` 200.57→221.65.
- **slack / unit20:** `_10` 134.33→135.10; `_5` 116.32→122.65; `_7` 290.95→300.00 TL (lost solve); `_9` 189.98→221.65.
- **slack / control:** `_6` 160.62→167.01; `_7` 297.62→300.00 TL (lost solve); `_9` 195.74→221.65.
- **slack + radial / unit10 + radial:** `_5` 116.63→134.34; `_6` 168.49→172.88.
- **slack + radial / unit20 + radial:** `_10` 129.97→136.62; `_5` 125.67→134.34; `_6` 163.31→172.88.
- **slack + radial / radial:** `_10` 131.81→136.62; `_5` 111.52→134.34.
- **slack + radial / control:** `_6` 160.62→172.88.

The combined `_7` control improvement, **297.62→191.86 seconds**, is a useful initial observation, not a separate structural family. Plain slack's `_7` failure and the `_5`/other regressions remain in the same predefined population. The reduced-unit-budget ratios above show how much of each aggregate can already arise from changing ordinary unit delivery.

## What activates and what the timing measures

A slack-assisted direction independently certifies strict follower profit improvement and nonpositive change in every resource except one. The omitted resource must have a strictly positive directional change; its normalized genuine follower slack becomes one more blocker alongside receiver-cap and donor-zero blockers. LP selector weights, including failed full-cone directions, supply guidance only. Every installed support passes outward residual/profit checks. Dense `>=` coefficients are rounded upward, the RHS downward, and omitted tiny positive terms receive compensation over genuine unit boxes. Continuous-target and unit-gate guards remain in force. No cached primal is submitted and no main branching policy is changed.

Mining adds no dedicated LP/probe routine. It reuses bounded selector guidance inside the shared five-second, three-round, 20-total-row allowance; changed continuation and captured points can still change actual probe/selector counts. All ten slack-enabled logs deliver ten slack rows. Totals are **slack: 43 unit and 50 slack rows, 1974 mining candidates, 59 certified support candidates, 14 rounds/probes/captures, 279 selector LP solves and 7252 reported direct iterations**; **slack + radial: 50 unit and 50 slack rows, 1440 mining candidates, 59 certified support candidates, 9 rounds/probes/captures, 222 selector LP solves and 3302 reported direct iterations**. All accepted capture sources are `annotated-root-joint-primal`. Certified support counts can exceed delivered counts because of duplicates, nonviolation or row caps; the counters are not interchangeable.

| Case suffix | Arm | Unit / slack rows | Mining / certified | Rounds / probes / captures | Selector LPs | Direct iterations | Producer seconds |
|---:|---|---|---|---|---:|---:|---:|
| 10 | slack | 10 / 10 | 637 / 10 | 3 / 3 / 3 | 50 | 1533 | 0.106066 |
| 10 | slack + radial | 10 / 10 | 816 / 19 | 2 / 2 / 2 | 62 | 792 | 0.072435 |
| 5 | slack | 7 / 10 | 466 / 18 | 3 / 3 / 3 | 64 | 1690 | 0.113688 |
| 5 | slack + radial | 10 / 10 | 143 / 10 | 2 / 2 / 2 | 43 | 669 | 0.062575 |
| 6 | slack | 8 / 10 | 105 / 10 | 3 / 3 / 3 | 64 | 1498 | 0.114047 |
| 6 | slack + radial | 10 / 10 | 91 / 10 | 2 / 2 / 2 | 42 | 687 | 0.063145 |
| 7 | slack | 10 / 10 | 162 / 10 | 2 / 2 / 2 | 36 | 978 | 0.072757 |
| 7 | slack + radial | 10 / 10 | 81 / 10 | 1 / 1 / 1 | 24 | 371 | 0.033077 |
| 9 | slack | 8 / 10 | 604 / 11 | 3 / 3 / 3 | 65 | 1553 | 0.111254 |
| 9 | slack + radial | 10 / 10 | 309 / 10 | 2 / 2 / 2 | 51 | 783 | 0.067849 |

The combined `_7` run reaches its 20-row cap after one round; other combined runs use two rounds. Plain slack uses two or three. Preparation is charged to solver time. Reported direct iterations omit some nested annotated-probe work and are not the complete effort budget. Start/end one-minute load snapshots span 1.01–3.16; they do not establish a causal explanation for timing differences.

First main-root bounds after ordinary separation, at printed precision:

| Case suffix | Control | Slack | Radial | Slack + radial |
|---:|---:|---:|---:|---:|
| 10 | 17855.6 | 17855.6 | 23670.9 | 23670.9 |
| 5 | 18429.9 | 18429.9 | 24048.2 | 24048.2 |
| 6 | 17625.8 | 17625.8 | 22991.1 | 22991.1 |
| 7 | 18018.5 | 18018.5 | 23376.2 | 23376.2 |
| 9 | 18282.0 | 18282.0 | 23555.5 | 23555.5 |

Slack adds no printed objective-bound gain over control, and slack plus radial equals the radial floor in every case. These measurements show changed search behavior rather than an additional first-root objective-bound lift. Successful delivery alone does not establish reliable tree reduction; the complete matching-budget timing comparisons determine the performance interpretation.

## Interpretation and remaining evidence

The combined arm remains promising after the unit-budget controls, but it is single-seed evidence and needs the predefined repeats. Plain slack's lost solve rules out a family-wide plain-slack gain in this screen. The fixed-helper rank arm is retained as a comparator, without importing a positive rank conclusion from other source versions. The cohort is five instances and one algorithmic seed; it is not a full-library sample or repeated measurement of an identical search path.

The separately predefined eight-arm seeds-1/2 campaign (80 logs/96 preflights) is pending and **excluded from these seed-0 aggregates**. It repeats the whole cohort, including `_7` and every observed regression, to test whether the combined signal survives. Keep slack and rank default-off until that complete evidence and a valid structural selection policy support a broader claim.
