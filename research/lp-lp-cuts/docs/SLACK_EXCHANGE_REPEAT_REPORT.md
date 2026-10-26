# Slack-assisted conic exchange: complete three-seed evidence

The combined **slack + radial profile solves 15/15 case/seed pairs**, matching control, and improves the pooled shifted geometric mean runtime by about **9.7%**: candidate/control ratios **0.903251 / 0.902917** at shifts 1 / 10. Each seed improves the cohort average, but only eight of 15 individual pairs are faster. Incremental slack benefit is mixed: versus unit10 + radial it gains one solve yet is slightly slower on the 14 common solves (**1.005632 / 1.005118**), with a substantial seed-1 `_7` regression. Plain slack solves **13/15 versus 14/15 unit10** and remains negative on coverage. The evidence supports the measured combined profile on this cohort, not a general claim that slack rows improve every matched unit configuration or automatic coverage of a broader class.

## Scope and independent audit

The full seed-0 evidence consists of 45 records/54 preflights: six initial arms, the predeclared unit10 ablation, and two matching radial unit-budget controls. Seeds 1 and 2 repeat **all eight non-rank arms on all five cases**: another 80 records/96 preflights. Thus this audit covers **125 completed records and 150 actual-configuration known-objective preflights**. The repeated timing population is 120 records (eight profiles × five cases × three seeds); the five seed-0 rank records remain separate diagnostics and are never pooled as a repeated arm.

Every arm uses all `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases, a 300-second limit including preparation/certification, three concurrent single-thread jobs, and sequential configurations. The whole cohort, including all `_7` failures and every seed-0 regression, is repeated without outcome-based case filtering. All 25 runs use source `417c94880bb618baa185df01ceb88065ac29581a` and `/home/tkleinert/bench-pins/lp-slack-conic-417c94880/highs-bilevel`. Its archived validation finishes 221/221 bilevel and 4/4 focused controls passing. The pin sidecar records validated source head `a37dca5ac4162db00829768fdc954e4fa43d27f9`, unchanged native source between build and the recorded commit, and an older embedded build hash.

This audit independently verifies all **125** raw terminal statuses, exit codes, objective bounds, gaps, final solver `Timing` values, producer counters and completion/load footers. Bounds satisfy the recorded reference intervals at the standard 1e-4 relative tolerance. All **150** raw preflight objectives/statuses pass; every saved run/reference/all-pair flag is zero. All **460 within-seed case/arm pair comparisons** also pass primal-versus-dual checks. All seven private-pin manifest hashes and all four complete input manifests (the same 70 OR35 plus ten OR15 files) match. Forced `LD_LIBRARY_PATH`/`ldd` resolves the private library, and no process still executes this frozen pin at audit time.

The actual evaluation database contains **404 labels across 361 directories**. All 282 live labels across 239 directories are preserved, with zero missing labels; all 25 audited run labels are present. Finalization markers account for 30 + 5 + 10 + 80 tracked logs. Configuration matching checks the pin, case set, seed arguments, limit, jobs, threads and each arm's environment profile. This audit performs no solves, builds, Git mutations or database/dashboard changes.

The [seed-0 report](SLACK_EXCHANGE_TIMING_REPORT.md), [repeat analysis](../results/or15_slack_repeat/analysis.json), [repeat integrity record](../results/or15_slack_repeat/integrity.json) and [predefined repeat plan](../results/or15_slack_repeat/or15-slack-repeat-plan.json) retain provenance. The new [combined JSON](../results/or15_slack_repeat_combined/combined-analysis.json), [all 125 records](../results/or15_slack_repeat_combined/all-cases.tsv) and [all paired case/seed outcomes](../results/or15_slack_repeat_combined/paired-comparisons.tsv) retain exact denominators, node counts, gaps, root bounds, mechanisms and full regression lists. Later global-menu source/tests and detect-only census work are separate from this immutable static-row timing evidence.

## Complete pooled and per-seed comparisons

`unit20` allows 20 ordinary conic rows; `unit10` allows ten. Slack reserves ten of its shared 20 slots for slack rows, leaving at most ten unit rows. Both budgets are therefore necessary controls. Matching a cap does not freeze the selected supports or subsequent captured points: these are comparisons of the whole bounded preparation policies. No cached primal is injected and no main branching rule changes. Critical/vector bounds and other experimental producers are explicitly disabled; radial arms enable the early uniform radial floor.

An observation is a **case/seed pair**; the pooled denominator is 15, not 15 distinct instances. Ratios are candidate/comparator, below one favoring the candidate. Common means use only pairs solved by both arms. Capped means retain every planned pair at `min(300, recorded seconds)`; a timeout remains unsolved. Both ratio columns report **shift 1 / shift 10**. “Optimal” uses the solver's 0.01% relative gap tolerance.

| Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | All-15 capped ratio 1 / 10 |
|---|---|---:|---|---|---|
| slack + radial / control | 15/15 → 15/15 | 15 | 8 / 7 | 0.903251 / 0.902917 | 0.903251 / 0.902917 |
| slack + radial / radial | 13/15 → 15/15 | 13 | 8 / 5 | 0.898251 / 0.896902 | 0.863125 / 0.861642 |
| slack + radial / unit20 + radial | 13/15 → 15/15 | 13 | 4 / 9 | 0.987611 / 0.986688 | 0.961281 / 0.960148 |
| slack + radial / unit10 + radial | 14/15 → 15/15 | 14 | 7 / 7 | 1.005632 / 1.005118 | 0.953867 / 0.953136 |
| slack / unit10 | 14/15 → 13/15 | 12 | 5 / 7 | 0.993921 / 0.993814 | 0.995437 / 0.995386 |
| slack / unit20 | 14/15 → 13/15 | 12 | 5 / 7 | 1.041680 / 1.041468 | 1.034648 / 1.034300 |
| slack / control | 15/15 → 13/15 | 13 | 7 / 6 | 0.961036 / 0.961234 | 0.967465 / 0.967774 |
| unit10 / unit20 | 14/15 → 14/15 | 14 | 8 / 6 | 1.042272 / 1.042028 | 1.039391 / 1.039094 |
| unit10 + radial / unit20 + radial | 13/15 → 14/15 | 12 | 7 / 5 | 0.986669 / 0.986528 | 1.007772 / 1.007357 |

All gained/lost solves in the primary comparisons:

- **slack + radial / control:** gained none; lost none.
- **slack + radial / radial:** gained s1 `_6`, s1 `_9`; lost none.
- **slack + radial / unit20 + radial:** gained s1 `_7`, s2 `_7`; lost none.
- **slack + radial / unit10 + radial:** gained s0 `_10`; lost none.
- **slack / unit10:** gained s1 `_7`; lost s0 `_7`, s2 `_7`.

The gain versus unit10 + radial is **seed-0 `_10`**, not a new gained solve in either repeat seed. Against unit20 + radial the combined arm gains `_7` at both repeat seeds, but the lower unit budget alone also solves those pairs. Those facts prevent attributing the coverage difference solely to additional slack rows without considering the complete profile.

| Seed | Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | All-five capped ratio 1 / 10 |
|---:|---|---|---:|---|---|---|
| 0 | slack + radial / control | 5/5 → 5/5 | 5 | 4 / 1 | 0.895042 / 0.893971 | 0.895042 / 0.893971 |
| 1 | slack + radial / control | 5/5 → 5/5 | 5 | 1 / 4 | 0.907638 / 0.908657 | 0.907638 / 0.908657 |
| 2 | slack + radial / control | 5/5 → 5/5 | 5 | 3 / 2 | 0.907122 / 0.906117 | 0.907122 / 0.906117 |
| 0 | slack + radial / radial | 5/5 → 5/5 | 5 | 3 / 2 | 0.898550 / 0.896481 | 0.898550 / 0.896481 |
| 1 | slack + radial / radial | 3/5 → 5/5 | 3 | 1 / 2 | 0.931730 / 0.932682 | 0.814676 / 0.814526 |
| 2 | slack + radial / radial | 5/5 → 5/5 | 5 | 4 / 1 | 0.878446 / 0.876454 | 0.878446 / 0.876454 |
| 0 | slack + radial / unit20 + radial | 5/5 → 5/5 | 5 | 2 / 3 | 0.963916 / 0.962687 | 0.963916 / 0.962687 |
| 1 | slack + radial / unit20 + radial | 4/5 → 5/5 | 4 | 2 / 2 | 0.970068 / 0.968992 | 0.971111 / 0.970299 |
| 2 | slack + radial / unit20 + radial | 4/5 → 5/5 | 4 | 0 / 4 | 1.036477 / 1.036280 | 0.948944 / 0.947540 |
| 0 | slack + radial / unit10 + radial | 4/5 → 5/5 | 4 | 2 / 2 | 0.922944 / 0.921236 | 0.801287 / 0.799613 |
| 1 | slack + radial / unit10 + radial | 5/5 → 5/5 | 5 | 2 / 3 | 1.115965 / 1.116975 | 1.115965 / 1.116975 |
| 2 | slack + radial / unit10 + radial | 5/5 → 5/5 | 5 | 3 / 2 | 0.970580 / 0.969618 | 0.970580 / 0.969618 |
| 0 | slack / unit10 | 5/5 → 4/5 | 4 | 1 / 3 | 1.025385 / 1.025677 | 1.022803 / 1.022948 |
| 1 | slack / unit10 | 4/5 → 5/5 | 4 | 3 / 1 | 0.984815 / 0.984632 | 0.979472 / 0.979248 |
| 2 | slack / unit10 | 5/5 → 4/5 | 4 | 1 / 3 | 0.972346 / 0.972075 | 0.984601 / 0.984595 |

The combined/control cohort ratios repeat near 0.90 at each seed. Yet `_7` is faster only at seeds 0 and 2: seed 1 regresses **276.65→292.58 seconds** against control and **199.99→292.58** against unit10 + radial. The latter matched comparison is **1.115965 / 1.116975** for the full seed-1 cohort; it cannot be removed when interpreting the initial gain. Combined/unit20 + radial has nine slower common pairs and four faster ones, despite its favorable pooled shifted mean and two gained solves. Average, coverage and per-case reliability answer different questions.

## Every case/seed outcome and failure

Times are final solver `Timing`. `TL` denotes a completed 300-second limit and shows its terminal gap. All other cells are Optimal. These two tables retain every observation in the eight repeated arms.

| Seed | Case suffix | Control | Radial | Unit20 + radial | Unit10 + radial | Slack + radial |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 10 | 141.84 | 131.81 | 129.97 | 300.00 TL (1.98%) | 136.62 |
| 0 | 5 | 139.67 | 111.52 | 125.67 | 116.63 | 134.34 |
| 0 | 6 | 160.62 | 206.83 | 163.31 | 168.49 | 172.88 |
| 0 | 7 | 297.62 | 289.59 | 269.53 | 277.73 | 191.86 |
| 0 | 9 | 195.74 | 206.33 | 177.97 | 196.77 | 175.03 |
| 1 | 10 | 151.23 | 136.19 | 133.19 | 131.44 | 163.36 |
| 1 | 5 | 229.42 | 179.21 | 139.20 | 139.09 | 119.96 |
| 1 | 6 | 196.88 | 300.00 TL (1.98%) | 162.07 | 161.92 | 197.47 |
| 1 | 7 | 276.65 | 290.54 | 300.00 TL (2.2%) | 199.99 | 292.58 |
| 1 | 9 | 196.90 | 300.00 TL (0.799%) | 294.06 | 223.65 | 202.30 |
| 2 | 10 | 165.76 | 145.86 | 127.04 | 147.43 | 139.13 |
| 2 | 5 | 124.68 | 109.30 | 135.32 | 121.86 | 137.56 |
| 2 | 6 | 177.33 | 227.79 | 169.70 | 159.14 | 173.77 |
| 2 | 7 | 296.33 | 269.76 | 300.00 TL (3.06%) | 257.37 | 200.18 |
| 2 | 9 | 194.60 | 253.14 | 192.71 | 204.83 | 195.11 |

| Seed | Case suffix | Unit20 | Unit10 | Slack |
|---:|---:|---:|---:|---:|
| 0 | 10 | 134.33 | 134.21 | 135.10 |
| 0 | 5 | 116.32 | 121.26 | 122.65 |
| 0 | 6 | 187.86 | 170.01 | 167.01 |
| 0 | 7 | 290.95 | 296.27 | 300.00 TL (0.213%) |
| 0 | 9 | 189.98 | 200.57 | 221.65 |
| 1 | 10 | 142.31 | 152.30 | 140.53 |
| 1 | 5 | 127.30 | 127.06 | 137.30 |
| 1 | 6 | 173.94 | 173.99 | 166.56 |
| 1 | 7 | 300.00 TL (0.0909%) | 300.00 TL (1.65%) | 287.53 |
| 1 | 9 | 204.33 | 204.18 | 201.23 |
| 2 | 10 | 155.30 | 138.58 | 142.14 |
| 2 | 5 | 116.65 | 217.58 | 170.76 |
| 2 | 6 | 170.11 | 169.24 | 177.05 |
| 2 | 7 | 290.25 | 289.84 | 300.00 TL (0.0805%) |
| 2 | 9 | 189.73 | 189.42 | 201.09 |

All time-limit outcomes across the complete 125-record audit:

| Seed | Case suffix | Arm | Terminal gap % |
|---:|---:|---|---:|
| 0 | 10 | unit10 + radial | 1.98 |
| 0 | 7 | slack | 0.213 |
| 1 | 6 | radial | 1.98 |
| 1 | 7 | unit20 | 0.0909 |
| 1 | 7 | unit20 + radial | 2.2 |
| 1 | 7 | unit10 | 1.65 |
| 1 | 9 | radial | 0.799 |
| 2 | 7 | slack | 0.0805 |
| 2 | 7 | unit20 + radial | 3.06 |

Plain slack/unit10 `_7` has **zero common-solved seeds**: slack gains seed 1 but loses seeds 0 and 2. Its near-one all-three capped ratio is not equivalent coverage. Plain slack has no gained solve against control and loses `_7` twice; its attractive common-solved averages cannot repair that negative result.

Every common-solved regression and lost solve in the five primary comparisons is retained explicitly below (comparator→candidate seconds):

- **slack + radial / control:** s0 `_6` 160.62→172.88; s1 `_10` 151.23→163.36; s1 `_6` 196.88→197.47; s1 `_7` 276.65→292.58; s1 `_9` 196.90→202.30; s2 `_5` 124.68→137.56; s2 `_9` 194.60→195.11.
- **slack + radial / radial:** s0 `_10` 131.81→136.62; s0 `_5` 111.52→134.34; s1 `_10` 136.19→163.36; s1 `_7` 290.54→292.58; s2 `_5` 109.30→137.56.
- **slack + radial / unit20 + radial:** s0 `_10` 129.97→136.62; s0 `_5` 125.67→134.34; s0 `_6` 163.31→172.88; s1 `_10` 133.19→163.36; s1 `_6` 162.07→197.47; s2 `_10` 127.04→139.13; s2 `_5` 135.32→137.56; s2 `_6` 169.70→173.77; s2 `_9` 192.71→195.11.
- **slack + radial / unit10 + radial:** s0 `_5` 116.63→134.34; s0 `_6` 168.49→172.88; s1 `_10` 131.44→163.36; s1 `_6` 161.92→197.47; s1 `_7` 199.99→292.58; s2 `_5` 121.86→137.56; s2 `_6` 159.14→173.77.
- **slack / unit10:** s0 `_10` 134.21→135.10; s0 `_5` 121.26→122.65; s0 `_7` 296.27→300.00 TL; s0 `_9` 200.57→221.65; s1 `_5` 127.06→137.30; s2 `_10` 138.58→142.14; s2 `_6` 169.24→177.05; s2 `_7` 289.84→300.00 TL; s2 `_9` 189.42→201.09.

## Per-instance three-seed statistics

`Common` is out of three paired seeds. Undefined means are `n/a`. These descriptive averages retain the failed-pair denominator in the separate capped column and do not authorize a switch on instance suffixes.

| Case suffix | Candidate / comparator | Solves comparator → candidate | Common | Common ratio 1 / 10 | All-three capped ratio 1 / 10 |
|---:|---|---|---:|---|---|
| 10 | slack + radial / control | 3/3 → 3/3 | 3 | 0.955854 / 0.955921 | 0.955854 / 0.955921 |
| 5 | slack + radial / control | 3/3 → 3/3 | 3 | 0.821579 / 0.820210 | 0.821579 / 0.820210 |
| 6 | slack + radial / control | 3/3 → 3/3 | 3 | 1.018924 / 1.018845 | 1.018924 / 1.018845 |
| 7 | slack + radial / control | 3/3 → 3/3 | 3 | 0.772312 / 0.772813 | 0.772312 / 0.772813 |
| 9 | slack + radial / control | 3/3 → 3/3 | 3 | 0.972996 / 0.973078 | 0.972996 / 0.973078 |
| 10 | slack + radial / radial | 3/3 → 3/3 | 3 | 1.058499 / 1.058635 | 1.058499 / 1.058635 |
| 5 | slack + radial / radial | 3/3 → 3/3 | 3 | 1.004746 / 1.003256 | 1.004746 / 1.003256 |
| 6 | slack + radial / radial | 2/3 → 3/3 | 2 | 0.798516 / 0.798479 | 0.748686 / 0.748428 |
| 7 | slack + radial / radial | 3/3 → 3/3 | 3 | 0.791152 / 0.791664 | 0.791152 / 0.791664 |
| 9 | slack + radial / radial | 2/3 → 3/3 | 2 | 0.808589 / 0.808485 | 0.761083 / 0.760838 |
| 10 | slack + radial / unit20 + radial | 3/3 → 3/3 | 3 | 1.121891 / 1.122082 | 1.121891 / 1.122082 |
| 5 | slack + radial / unit20 + radial | 3/3 → 3/3 | 3 | 0.978370 / 0.978426 | 0.978370 / 0.978426 |
| 6 | slack + radial / unit20 + radial | 3/3 → 3/3 | 3 | 1.097181 / 1.097266 | 1.097181 / 1.097266 |
| 7 | slack + radial / unit20 + radial | 1/3 → 3/3 | 1 | 0.711832 / 0.711832 | 0.773805 / 0.774289 |
| 9 | slack + radial / unit20 + radial | 3/3 → 3/3 | 3 | 0.881437 / 0.880697 | 0.881437 / 0.880697 |
| 10 | slack + radial / unit10 + radial | 2/3 → 3/3 | 2 | 1.083006 / 1.083093 | 0.811101 / 0.808857 |
| 5 | slack + radial / unit10 + radial | 3/3 → 3/3 | 3 | 1.038928 / 1.038857 | 1.038928 / 1.038857 |
| 6 | slack + radial / unit10 + radial | 3/3 → 3/3 | 3 | 1.109667 / 1.109748 | 1.109667 / 1.109748 |
| 7 | slack + radial / unit10 + radial | 3/3 → 3/3 | 3 | 0.922930 / 0.923213 | 0.922930 / 0.923213 |
| 9 | slack + radial / unit10 + radial | 3/3 → 3/3 | 3 | 0.915146 / 0.915170 | 0.915146 / 0.915170 |
| 10 | slack / unit10 | 3/3 → 3/3 | 3 | 0.983969 / 0.983900 | 0.983969 / 0.983900 |
| 5 | slack / unit10 | 3/3 → 3/3 | 3 | 0.950003 / 0.948740 | 0.950003 / 0.948740 |
| 6 | slack / unit10 | 3/3 → 3/3 | 3 | 0.994573 / 0.994589 | 0.994573 / 0.994589 |
| 7 | slack / unit10 | 2/3 → 1/3 | 0 | n/a / n/a | 1.001505 / 1.001508 |
| 9 | slack / unit10 | 3/3 → 3/3 | 3 | 1.049582 / 1.049603 | 1.049582 / 1.049603 |

Combined/control `_6` is slower on the pooled per-instance measure. Every case has at least one combined/control regression across the three seeds. The combined profile's overall result is stronger than plain slack, but it is not uniformly favorable over seeds or comparators. No post hoc filename gate follows from these tables.

## Mechanism and separate seed-0 rank diagnostics

All 30 slack-enabled logs match the guarded domain and deliver **ten slack rows each**, for **300** slack rows in total. Plain slack adds 135 unit rows and combined adds 149; their complete totals are 285 and 299 conic rows respectively. Every accepted capture source is `annotated-root-joint-primal`. The combined profile also installs one independently certified 16/16-branch radial floor in every run. Row counts, certified support candidates and actual installed rows are distinct counters.

| Seed | Arm | Unit / slack rows | Mining / certified candidates | Rounds / probes / captures | Selector LPs | Direct iterations | Producer seconds per case |
|---:|---|---|---|---|---:|---:|---|
| 0 | slack | 43 / 50 | 1974 / 59 | 14 / 14 / 14 | 279 | 7252 | 0.072757–0.114047 |
| 1 | slack | 44 / 50 | 2352 / 69 | 15 / 15 / 15 | 288 | 7740 | 0.104133–0.114593 |
| 2 | slack | 48 / 50 | 1175 / 54 | 15 / 15 / 15 | 290 | 7561 | 0.105741–0.110134 |
| 0 | slack + radial | 50 / 50 | 1440 / 59 | 9 / 9 / 9 | 222 | 3302 | 0.033077–0.072435 |
| 1 | slack + radial | 49 / 50 | 2141 / 65 | 10 / 10 / 10 | 247 | 3686 | 0.033206–0.109069 |
| 2 | slack + radial | 50 / 50 | 818 / 50 | 8 / 8 / 8 | 189 | 2913 | 0.032586–0.066812 |

The cached support directions remain guidance only. Each slack row independently certifies strict follower profit improvement and every nonomitted resource residual, requires a positive omitted-resource change, and uses the genuine normalized resource slack as another blocker. Outward coefficient/RHS repair and positive-term omission compensation preserve global validity. Mining adds no dedicated LP/probe routine; changed continuation can alter counts within the shared five-second, three-round allowance of 20 total conic rows; the radial floor is separate. Reported direct iterations omit some nested probe work; solver times include preparation.

Every combined main-root bound after ordinary separation equals the corresponding radial-only and both radial unit-budget controls, at printed precision: **23670.9, 24048.2, 22991.1, 23376.2, 23555.5** on `_10`, `_5`, `_6`, `_7`, `_9`. Slack does not add a printed root objective-bound lift beyond the radial floor. Runtime differences concern the resulting search geometry, row allocation and trajectories. Start/end one-minute load snapshots span 1.01–4.18; these are environmental snapshots, not a causal explanation for any regression.

The source-417 rank arm was deliberately **not repeated** because the separate rank screens were negative. Its five seed-0 records remain here for completeness and count toward 125 logs/150 preflights, but do not enter any three-seed aggregate:

| Case suffix | Rank seconds | Gap % | Nodes | Unit / rank rows |
|---:|---:|---:|---:|---|
| 10 | 141.47 | 0.00999 | 211,263 | 10 / 2 |
| 5 | 141.87 | 0.00991 | 242,410 | 11 / 3 |
| 6 | 170.50 | 0.00999 | 282,069 | 10 / 1 |
| 7 | 290.30 | 0.01 | 515,562 | 12 / 0 |
| 9 | 203.17 | 0.01 | 338,473 | 12 / 3 |

## Supported conclusion

The repeated evidence supports a runtime improvement for the **whole static slack + radial profile against plain control on these five cases**, with equal 15/15 coverage. It also improves coverage against the measured radial/unit controls. It does **not** establish a general incremental speedup from slack rows: the common-solved mean is slightly worse than unit10 + radial, seed 1 is materially worse there, and plain slack loses coverage. Those distinctions matter when choosing the exact profile to evaluate or activate.

The cohort has five instances and three algorithmic seeds, not a full-library sample or repeated measurement of identical search paths. No automatic activation change is claimed by this report. A broader coefficient-defined activation claim must name the combined profile and its tested scope, preserve the budget controls and known regressions, and keep the unrelated global-menu experiment separate.
