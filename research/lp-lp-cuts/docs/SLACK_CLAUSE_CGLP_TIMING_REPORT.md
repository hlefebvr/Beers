# Slack-clause CGLP: complete three-seed timing study

The one-row profile has a modest pooled improvement and improves `pb6.dat-50` in all three paired seeds. The three-row profile is slower overall. This is evidence for continued work on cheap, selective delivery; it does not justify automatic activation or a novelty claim.

All seven predefined structurally eligible LUNGO cases, three arms and seeds 0/1/2 are retained: **63 completed logs and 54 saved actual-configuration preflights**. All use immutable executable/library pin `lp-slack-clause-cglp-7dde0945a`, 300s, jobs 3, solver threads 1. Arms ran sequentially. Solver `Timing` includes preparation, discovery, native captures, CGLPs, certification and installation. Root guidance uses native first-LP captures; no old conic/slack/rank/radial/resource-core rows are installed. These are matched controls under the same binary, not comparisons with an older reference build.

## Pooled comparisons

Ratios below one favor the candidate. Shifted geometric means use each pair's common solved set; solve gains/losses are reported separately. Capped ratios include all 21 pairs with each runtime capped at 300s, and are descriptive timeout-sensitive summaries.

| Candidate / reference | Solves | Common | Faster / slower | Shift1 | Shift10 | Capped1 / capped10 |
|---|---:|---:|---:|---:|---:|---:|
| one-row / control | 20 / 20 | 19 | 12 / 7 | 0.948239 | 0.952621 | 0.952859 / 0.957092 |
| three-rows / control | 20 / 20 | 19 | 9 / 10 | 1.056692 | 1.054353 | 1.071558 / 1.069745 |
| three-rows / one-row | 20 / 20 | 19 | 3 / 16 | 1.117541 | 1.109962 | 1.124571 / 1.117704 |

## Per-seed comparisons

| Seed | Candidate / reference | Common | Shift1 / shift10 | Gained / lost solves |
|---:|---|---:|---:|---:|
| 0 | one-row / control | 6 | 1.005164 / 1.011428 | 1 / 0 |
| 0 | three-rows / control | 6 | 1.180652 / 1.173062 | 1 / 0 |
| 0 | three-rows / one-row | 7 | 1.147658 / 1.133973 | 0 / 0 |
| 1 | one-row / control | 7 | 0.876229 / 0.880345 | 0 / 0 |
| 1 | three-rows / control | 6 | 0.895089 / 0.899473 | 0 / 1 |
| 1 | three-rows / one-row | 6 | 1.049911 / 1.050171 | 0 / 1 |
| 2 | one-row / control | 6 | 0.981032 / 0.985148 | 0 / 1 |
| 2 | three-rows / control | 7 | 1.107806 / 1.103109 | 0 / 0 |
| 2 | three-rows / one-row | 6 | 1.153163 / 1.144048 | 1 / 0 |

## Every instance

Every row retains all three seeds. Ratios use the common solved seeds for the indicated pair. The complete per-seed times and statuses follow so that timeout exclusions remain visible.

| Instance | One / off shift1 / shift10 | Three / off shift1 / shift10 | Three / one shift1 / shift10 |
|---|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 0.927345 / 0.927246 (n=3) | 1.028136 / 1.028383 (n=3) | 1.108687 / 1.109073 (n=3) |
| OR30x100-0.50_5.dat-50 | 0.814462 / 0.813144 (n=3) | 1.064558 / 1.062762 (n=3) | 1.307068 / 1.306979 (n=3) |
| OR30x100-0.50_6.dat-50 | 0.954358 / 0.954181 (n=3) | 0.990316 / 0.990140 (n=3) | 1.037677 / 1.037686 (n=3) |
| OR30x100-0.50_7.dat-50 | 1.072516 / 1.072516 (n=1) | 0.984810 / 0.984803 (n=2) | 0.961560 / 0.961580 (n=2) |
| OR30x100-0.50_9.dat-50 | 1.131547 / 1.131732 (n=3) | 1.116191 / 1.116230 (n=2) | 0.942135 / 0.942026 (n=2) |
| pb6.dat-50 | 0.847339 / 0.847056 (n=3) | 1.067039 / 1.066921 (n=3) | 1.259283 / 1.259564 (n=3) |
| sento1.dat-50 | 1.004812 / 1.005128 (n=3) | 1.153250 / 1.154389 (n=3) | 1.147727 / 1.148499 (n=3) |

| Seed | Instance | Off s | One-row s | Three-rows s |
|---:|---|---:|---:|---:|
| 0 | OR30x100-0.50_10.dat-50 | 143.28 | 142.53 | 142.75 |
| 0 | OR30x100-0.50_5.dat-50 | 140.87 | 135.24 | 172.55 |
| 0 | OR30x100-0.50_6.dat-50 | 159.61 | 171.01 | 176.84 |
| 0 | OR30x100-0.50_7.dat-50 | 300.00 (TL) | 297.15 | 297.05 |
| 0 | OR30x100-0.50_9.dat-50 | 193.81 | 211.40 | 227.52 |
| 0 | pb6.dat-50 | 25.53 | 21.47 | 33.38 |
| 0 | sento1.dat-50 | 78.06 | 85.28 | 102.47 |
| 1 | OR30x100-0.50_10.dat-50 | 152.55 | 142.61 | 149.41 |
| 1 | OR30x100-0.50_5.dat-50 | 229.08 | 134.16 | 172.43 |
| 1 | OR30x100-0.50_6.dat-50 | 199.00 | 174.39 | 183.14 |
| 1 | OR30x100-0.50_7.dat-50 | 277.87 | 298.02 | 275.64 |
| 1 | OR30x100-0.50_9.dat-50 | 198.54 | 204.93 | 300.00 (TL) |
| 1 | pb6.dat-50 | 32.36 | 26.24 | 26.25 |
| 1 | sento1.dat-50 | 76.36 | 69.97 | 71.61 |
| 2 | OR30x100-0.50_10.dat-50 | 167.06 | 143.27 | 186.05 |
| 2 | OR30x100-0.50_5.dat-50 | 126.15 | 121.29 | 165.17 |
| 2 | OR30x100-0.50_6.dat-50 | 180.27 | 166.90 | 171.72 |
| 2 | OR30x100-0.50_7.dat-50 | 298.63 | 300.00 (TL) | 291.97 |
| 2 | OR30x100-0.50_9.dat-50 | 196.80 | 253.24 | 208.86 |
| 2 | pb6.dat-50 | 26.73 | 23.85 | 30.62 |
| 2 | sento1.dat-50 | 72.92 | 73.89 | 90.82 |

## Solve flips and subset interpretation

The seed0 control times out on OR `_7`; both enabled arms solve in 297.15/297.05s. Seed1 control and one-row solve `_7` in 277.87/298.02s, while three-rows takes 275.64s. Seed2 control and three-rows solve `_7` in 298.63/291.97s, while one-row times out. Thus the one-row seed0 gained solve is offset by its seed2 lost solve; the three-row gained `_7` solve is offset by its seed1 lost `_9` solve (300s versus 198.54s control and 204.93s one-row). All of these deadline outcomes remain in the analysis. Near-deadline flips do not establish a reliable speedup.

`pb6.dat-50` is the clearest repeatable one-row subset: 21.47/26.24/23.85s versus 25.53/32.36/26.73s off, improvements of 15.9%, 18.9%, 10.8%. Three-rows instead takes 33.38/26.25/30.62s, and publishes only one row in seed1. This supports the one-row profile on this instance; one retrospectively identified instance and three seeds do not define a general automatic selection rule.

OR `_5` is also faster with one-row in all seeds (135.24/134.16/121.29s versus 140.87/229.08/126.15s). The large pooled gain is driven by the slow seed1 control; seeds0/2 improve only about4%. OR `_10` is nominally faster in all seeds, but seed0 publishes no cut and improves only 0.5%, so that row-free move cannot be attributed to a delivered CGLP row. OR `_9` regresses with one-row in all seeds. Sento1 and OR `_6` have mixed directions. None of these models is discarded.

No formal significance claim is made. This is a predefined seven-case, three-paired-seed study with trajectory and run-level variation. The promising pb6 result merits a further controlled repeat or a structural hypothesis; the present data do not establish a safe automatic trigger. More cuts are not consistently better, and root-only progress is not substituted for end-to-end performance.

## First delivered source structure

The first successful row is identical between the one-row and three-row profiles whenever either is active. Donor counts below are generation data, independently of time-limit completion. Term count equals donor-count+2; zero means no delivered row. These are retrospective descriptive groups of sources found at the captured point, not a validated automatic policy.

| Instance | Seed0 donors / terms | Seed1 donors / terms | Seed2 donors / terms |
|---|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 0 / 0 | 1 / 3 | 1 / 3 |
| OR30x100-0.50_5.dat-50 | 1 / 3 | 1 / 3 | 1 / 3 |
| OR30x100-0.50_6.dat-50 | 1 / 3 | 3 / 5 | 1 / 3 |
| OR30x100-0.50_7.dat-50 | 1 / 3 | 3 / 5 | 4 / 6 |
| OR30x100-0.50_9.dat-50 | 3 / 5 | 3 / 5 | 2 / 4 |
| pb6.dat-50 | 3 / 5 | 2 / 4 | 3 / 5 |
| sento1.dat-50 | 2 / 4 | 2 / 4 | 1 / 3 |

| First-source group | Pairs / common | One / off solves | Shift1 / shift10 | Gained / lost |
|---|---:|---:|---:|---:|
| inactive | 1 / 1 | 1 / 1 | 0.994765 / 0.994765 | 0 / 0 |
| singleton-donor | 9 / 8 | 9 / 8 | 0.901234 / 0.900341 | 1 / 0 |
| multiple-donors | 11 / 10 | 10 / 11 | 0.982986 / 0.993359 | 0 / 1 |

The naturally defined singleton-donor group contains OR `_5` in all three seeds and the two active OR `_10` seeds, but also the OR `_6` seed0 regression and sento1 seed2 regression. All pb6 winners instead have multiple donors, as do all three OR `_9` regressions. Donor count alone therefore does not explain or safely select the favorable cases. A further matched repeat of the consistently favorable OR `_5` profile would test reproducibility; an automatic structural trigger needs additional evidence.

## Delivery, certification and timing

| Arm | Delivered rows | Complete logged terms | Inactive cases | Final captured prefixes / flat | Preparation sum / max s | Module sum / max s |
|---|---:|---:|---:|---:|---:|---:|
| control | 0 | 0 / 0 | 0 | 0 / 0 | 0.00 / 0.00 | 0.000000 / 0.000000 |
| one-row | 20 | 79 / 79 | 1 | 20 / 20 | 2.43 / 0.29 | 2.376812 / 0.285588 |
| three-rows | 58 | 242 / 242 | 1 | 20 / 20 | 6.97 / 0.69 | 6.908889 / 0.687997 |

The independent raw-log audit finds 0 first-success prefix mismatches across 21 paired one/three-row case-seeds; 1 pair has no successful source in either arm. Prefix comparison includes receiver, donor IDs and weights, resource maps, all-term counts and actual/math violation. It is separate from row-count/deadline effects: the three-row profile may add later rows, while pb6 seed1 stops after its shared first row because the current pool has no further eligible clause. Neither seed0 OR `_10` arm adds a row; all other active prefixes are retained.

Every logged delivered source is marked independently re-certified by the native module, has positive mathematical and mapped violation, and covers donor-count+2 terms. Summary terms equal the sum of all delivered source terms. Old-family installation counters are zero. This analysis audits quiet-log consistency and term coverage; it does not replay the complete multipliers for every real-model row. Exact proof replay and current-source correctness validation are separate artifacts under `slack_clause_cglp_native_validation`.

Every available final native capture after an installed prefix is flat to 1e-9 relative tolerance. Auxiliary native first-LP objectives are guidance and are kept separate from the main solver root relaxation, after-separation objective, and initial B&B bound. Main root values are retained with their printed precision in the root-pairing artifact. The timings can change through trajectories or geometry without changing the objective; a flat bound neither proves irrelevance nor establishes a benefit. Conversely, source-point violation alone is not a main root-bound gain.

The main root relaxation is identical at its printed precision for all three arms on every paired case. Main after-separation/B&B-start bounds also agree except OR `_9`. In seeds 0/2, both enabled profiles reach 18292.82087 versus 18281.96566 off; in seed1, off/three reach 18292.82087 while one-row starts at 18281.96566. OR `_9` nevertheless regresses with one-row in every seed. This distinguishes a main-root change after ordinary separation from an auxiliary native capture, and shows why neither bound movement nor source violation is a timing verdict.

Native capture simplex iterations/seconds are logged separately from direct CGLP/selector work; the direct 200000-iteration allowance does not bound native work. All preparation stays inside the shared 10s limit here. Off/on includes the entire capture/discovery/row package; no probe-only/no-row arm isolates installed-row effects.

## Integrity and reproduction

All 63 final statuses/exit codes/completion markers, 54 preflight passes, 14 input hashes, immutable pin hashes, frozen flags and all paired primal-versus-proven-dual checks pass; reference flags: **0**. No logs or outcomes were excluded. Stored independent reference intervals are included in the JSON; a status of Optimal uses the solver's 1e-4 relative gap tolerance.

Run `python3 research/lp-lp-cuts/scripts/audit_slack_clause_cglp_campaign.py` after timing to regenerate the artifacts without builds or solver calls. Evidence: [`independent-pooled-audit.json`](../results/slack_clause_cglp_all_seeds/independent-pooled-audit.json), [`all-cases.tsv`](../results/slack_clause_cglp_all_seeds/all-cases.tsv), [`first-success-prefix-pairing.json`](../results/slack_clause_cglp_all_seeds/first-success-prefix-pairing.json), [`main-root-pairing.json`](../results/slack_clause_cglp_all_seeds/main-root-pairing.json). Frozen plans, pin provenance, actual-configuration preflights and finalized generic analyses remain in `high7_slack_clause_cglp` and `high7_slack_clause_cglp_repeat`.
