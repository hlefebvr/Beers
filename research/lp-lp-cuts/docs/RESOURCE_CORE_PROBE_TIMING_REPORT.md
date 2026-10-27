# Resource-core probe variants: complete three-seed study

The guided-core profiles do not establish a clear new end-to-end benefit over feature-off on this seven-case cohort. SD-guided cores retain20/21 solves with common shifted means within1.5% of off; native-guided cores gain one solve but are3.1% slower on the common solved set. The common uniform-floor profile loses more solves than it gains and is about5% slower. Keep these mixed results separate from evidence of cut delivery or probe-bound movement. All four arms and every regression remain in the tables; no automatic activation or novelty claim is made.

The study has84 completed outcomes,72 saved actual-configuration preflights,300s per case,jobs3/thread1, and immutable pin `lp-resource-core-probe-42e027105`. Main seed0 and seed1 ran before interruption; seed2 resumed at10:10UTC on27October after a downtime gap. Three unfinished seed2-control logs and all original parameters were preserved. The28 completed seed1 logs were hash-checked unchanged. There is no claim of one continuous timing session.

## Pooled comparisons

Ratios below one favor the candidate; common solved sets and gained/lost outcomes are stated separately.

| Candidate / reference | Solves | Common pairs | Faster / slower | Shift1 ratio | Shift10 ratio |
|---|---:|---:|---:|---:|---:|
| uniform-floor / control | 19 / 20 | 18 | 8 / 10 | 1.055161 | 1.050563 |
| core-sd / control | 20 / 20 | 20 | 12 / 8 | 0.991063 | 0.985156 |
| core-native / control | 21 / 20 | 20 | 12 / 8 | 1.030865 | 1.030737 |
| core-sd / uniform-floor | 20 / 19 | 18 | 11 / 7 | 0.938110 | 0.935858 |
| core-native / uniform-floor | 21 / 19 | 19 | 7 / 12 | 0.984029 | 0.988166 |
| core-native / core-sd | 21 / 20 | 20 | 11 / 9 | 1.040161 | 1.046269 |

The strongest per-instance timing signal is `OR30x100-0.50_5.dat-50`: pooled shift1 ratios are0.822492 for uniform/off and0.806615 for SD-core/off. SD-core/uniform is0.980697, so most of that improvement is already present with the common full-resource floor; it does not establish a substantial incremental gain from reduced-core rows. These are exploratory per-instance observations from the retained cohort, not held-out family certification.

Both new profiles preserve the two seed1 solves lost by uniform (`_6` and `_9`), but feature-off already solves those cases. Native's uniquely gained seed0 `_7` solve is also gained by uniform. On `sento1.dat-50`, pooled shift1 ratios versus off are1.257265 for uniform,1.384908 for SD-core and1.198805 for native-core. Those regressions remain in every aggregate.

## Per-seed comparisons

| Seed | Candidate / reference | Common pairs | Shift1 / shift10 | Gained / lost solves |
|---:|---|---:|---:|---|
| 0 | uniform-floor / control | 6 | 1.073957 / 1.066390 | 1 / 0 |
| 0 | core-sd / control | 6 | 1.127841 / 1.115980 | 0 / 0 |
| 0 | core-native / control | 6 | 1.141206 / 1.132983 | 1 / 0 |
| 0 | core-sd / uniform-floor | 6 | 1.050173 / 1.046502 | 0 / 1 |
| 0 | core-native / uniform-floor | 7 | 1.050122 / 1.049395 | 0 / 0 |
| 0 | core-native / core-sd | 6 | 1.011850 / 1.015236 | 1 / 0 |
| 1 | uniform-floor / control | 5 | 0.964452 / 0.964956 | 0 / 2 |
| 1 | core-sd / control | 7 | 0.875686 / 0.875267 | 0 / 0 |
| 1 | core-native / control | 7 | 0.972302 / 0.979180 | 0 / 0 |
| 1 | core-sd / uniform-floor | 5 | 0.860109 / 0.857040 | 2 / 0 |
| 1 | core-native / uniform-floor | 5 | 1.011684 / 1.021301 | 2 / 0 |
| 1 | core-native / core-sd | 7 | 1.110332 / 1.118721 | 0 / 0 |
| 2 | uniform-floor / control | 7 | 1.108203 / 1.101864 | 0 / 0 |
| 2 | core-sd / control | 7 | 1.004137 / 0.997750 | 0 / 0 |
| 2 | core-native / control | 7 | 1.001852 / 1.001581 | 0 / 0 |
| 2 | core-sd / uniform-floor | 7 | 0.906094 / 0.905511 | 0 / 0 |
| 2 | core-native / uniform-floor | 7 | 0.904033 / 0.908987 | 0 / 0 |
| 2 | core-native / core-sd | 7 | 0.997724 / 1.003839 | 0 / 0 |

## Every model and seed

| Seed | Instance | Off s | Uniform s | SD-core s | Native-core s |
|---:|---|---:|---:|---:|---:|
| 0 | OR30x100-0.50_10.dat-50 | 142.12 | 132.06 | 138.10 | 137.81 |
| 0 | OR30x100-0.50_5.dat-50 | 139.88 | 112.05 | 126.04 | 120.25 |
| 0 | OR30x100-0.50_6.dat-50 | 160.11 | 207.09 | 176.49 | 268.95 |
| 0 | OR30x100-0.50_7.dat-50 | 300.00 (TL) | 290.20 | 300.00 (TL) | 284.00 |
| 0 | OR30x100-0.50_9.dat-50 | 193.62 | 206.85 | 181.72 | 190.83 |
| 0 | pb6.dat-50 | 25.67 | 34.35 | 37.16 | 36.55 |
| 0 | sento1.dat-50 | 78.38 | 87.94 | 124.15 | 88.70 |
| 1 | OR30x100-0.50_10.dat-50 | 152.27 | 137.85 | 132.59 | 139.04 |
| 1 | OR30x100-0.50_5.dat-50 | 226.47 | 179.51 | 131.97 | 212.31 |
| 1 | OR30x100-0.50_6.dat-50 | 198.57 | 300.00 (TL) | 170.67 | 181.47 |
| 1 | OR30x100-0.50_7.dat-50 | 280.03 | 291.45 | 183.70 | 292.99 |
| 1 | OR30x100-0.50_9.dat-50 | 198.53 | 300.00 (TL) | 231.85 | 201.80 |
| 1 | pb6.dat-50 | 32.38 | 29.57 | 27.97 | 23.37 |
| 1 | sento1.dat-50 | 76.43 | 93.45 | 104.55 | 103.75 |
| 2 | OR30x100-0.50_10.dat-50 | 167.19 | 146.53 | 157.00 | 148.85 |
| 2 | OR30x100-0.50_5.dat-50 | 125.67 | 110.13 | 125.68 | 121.95 |
| 2 | OR30x100-0.50_6.dat-50 | 178.83 | 228.27 | 166.40 | 195.03 |
| 2 | OR30x100-0.50_7.dat-50 | 297.45 | 270.02 | 258.84 | 293.78 |
| 2 | OR30x100-0.50_9.dat-50 | 196.13 | 252.83 | 184.48 | 193.61 |
| 2 | pb6.dat-50 | 26.78 | 33.27 | 31.64 | 26.34 |
| 2 | sento1.dat-50 | 72.60 | 105.17 | 88.98 | 81.41 |

## Mechanism and integrity

Uniform full-floor prefix mismatches across enabled arms: 0 of21 case/seeds. The independently reparsed status/reference/all-pair flags total 0. Every original pin/input hash and saved preflight was checked after timing.

| Arm | Full rows | Reduced rows | Flat probe objectives / probed cases | Native calls / captures | Preparation sum s |
|---|---:|---:|---:|---:|---:|
| control | 0 | 0 | 0 / 0 | 0 / 0 | 0.00 |
| uniform-floor | 21 | 0 | 0 / 0 | 0 / 0 | 0.39 |
| core-sd | 21 | 63 | 21 / 21 | 0 / 0 | 4.55 |
| core-native | 21 | 52 | 15 / 21 | 73 / 73 | 81.10 |

Private-SD probe objectives remain flat in all21 model/seeds. Native probe objectives move in the six imkp model/seeds: `pb6.dat-50` rises from about528.109 to531.230 and `sento1.dat-50` from891.538 to907.074 on every seed. The15 OR probe objectives remain flat. This supplies a concrete limitation of using probe-bound movement as a value criterion: the native imkp improvements accompany pooled runtime ratios1.0040 and1.1988 versus off, respectively. The native profile also consumes81.10s of preparation in total versus4.55s for SD and0.39s for uniform.

Published rows and root-probe progress are mechanism evidence, not evidence of solve-time benefit. Compare each guided-core profile against the common uniform-floor arm for incremental profile value, and against off for end-to-end value. These comparisons include probing, generation, certification and insertion; there is no probe-only/no-row arm to separate those effects. A flat probe objective does not rule out effects deeper in the tree. Native probe work is separately logged and is not covered by the direct200000-iteration allowance.

Artifacts: [`independent-pooled-audit.json`](../results/resource_core_probe_all_seeds/independent-pooled-audit.json), [`all-cases.tsv`](../results/resource_core_probe_all_seeds/all-cases.tsv), and [`full-floor-pairing.json`](../results/resource_core_probe_all_seeds/full-floor-pairing.json). Generic analyses, frozen plans, pin provenance, and preflight transcripts remain under `high7_resource_core_probe` and `high7_resource_core_probe_repeat`. Incomplete interrupted logs are recovery evidence only, not outcomes.
