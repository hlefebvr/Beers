# Rank-three conic unions: complete frozen screen and clean reference

The frozen rank-three configuration provides **no runtime improvement** on this complete five-case screen. Against the predeclared clean unit-only baseline, rank solves 5/5 in both arms but is slower overall: candidate/comparator shifted geometric mean ratios are **1.031448 / 1.030585** at shifts 1 / 10, with two faster and three slower cases. With radial, rank solves **4/5 versus 5/5**, losing `_9` at a 3.09% gap. The nearly equal common-solved average excludes that lost solve; the all-five capped ratios are **1.108734 / 1.110121**. Keep rank-three default-off. This screen does not justify automatic activation or a positive rank timing claim.

## Scope, integrity and the clean reference

All five `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases ran at seed 0, 300 seconds including preparation/certification, three concurrent single-thread jobs, sequential configurations. The original four arms compare unit conic versus rank-enabled conic, each with and without early radial. A fifth arm repeats the entire unit-only baseline under the same immutable pin and identical configuration. This is an incremental rank ablation: there is no pure-off arm in this screen. The earlier [complete conic comparison](CONIC_EXCHANGE_TIMING_REPORT.md) retains the separate three-seed off/unit evidence.

All 25 logs use source `35f9398627d1d0be2a558fc979d112d11054d263` and `/home/tkleinert/bench-pins/lp-conic-rank-35f939862/highs-bilevel`. The pin sidecar records Release validation, 221 bilevel tests, four focused controls and ten actual OR15 mechanism checks; the archived complete test log reports 221/221 passes. The earlier failed sparse test fixture is retained separately in [native validation artifacts](../results/conic_rank_native_validation/); it is not a passing validation result. The embedded executable build hash predates the source commit.

This audit independently rehashed every pin-manifest entry and both campaigns' shared input manifests (70 OR35 files plus ten OR15 files), with no mismatch. Forced `LD_LIBRARY_PATH` plus `ldd` resolves the private pinned library. All **25/25** raw status/exit/time/counter records and completion footers agree with the saved analyses. All **30/30** raw actual-configuration preflight objectives/statuses pass: 24 original and six clean-reference preflights. Saved run/reference/all-pair flags are zero; the two primary comparisons also pass cross-run primal/dual checks at the standard 1e-4 relative tolerance.

The actual task database contains **379 distinct labels across 336 result directories**. The live database has 282 labels across 239 directories, and every live label remains present in the task database. Both campaigns are finalized. The clean finalizer explicitly routes `lp-or15-rank-clean-unit-unit-s0-300` to the already-finalized `lp-or15-rank-rank-s0-300` as its external bookkeeping comparator. Source/path, seed arguments, jobs, threads, limit, instance directory and all five cases match; only the rank gate differs. The report presents that comparison in the intended **rank / clean unit** direction. This audit changes no solver, Git state, database or dashboard metadata.

The [original analysis](../results/or15_rank/analysis.json), [clean analysis](../results/or15_rank_clean_unit/analysis.json), [combined audit/statistics](../results/or15_rank_combined/combined-analysis.json) and [complete 25-record TSV](../results/or15_rank_combined/all-cases.tsv) preserve the source records and exact denominators.

## Predeclared timing interference

Commit `33de7f242` announced background Git auto-packing at **21:30:42 UTC**, the same second as the original unit baseline's recorded start (`21:30:42.133838`) and parameter-file modification (`21:30:42.131611`). No GC/repack process was observed at 21:30:56; its exact duration and CPU load are unknown. Before timing outcomes were read, the whole five-case unit baseline was queued for a clean rerun after the original screen. The [predeclared interference note](../results/or15_rank/timing-interference.md) retains that decision. The later unit-plus-radial reference did not overlap the announced Git event.

The original unit arm remains a diagnostic comparison. Its shifted mean is only about 0.15% above the clean rerun; that difference neither measures GC duration nor proves a GC effect. The primary rank conclusion uses the clean baseline, and both comparisons are negative overall. No instance is selected or removed based on its timing.

## Complete paired performance and every regression

Ratios are candidate/comparator; values above one favor the comparator. Common means use only cases solved by both arms. Capped means retain all five cases at `min(300, recorded seconds)`; a timeout remains unsolved. Both columns report **shift 1 / shift 10**. “Optimal” means the solver's 0.01% relative gap tolerance.

| Candidate / comparator | Solves comparator → candidate | Common | Faster / slower | Common ratio 1 / 10 | Capped all-five ratio 1 / 10 |
|---|---|---:|---|---|---|
| rank / clean unit | 5/5 → 5/5 | 5 | 2 / 3 | 1.031448 / 1.030585 | 1.031448 / 1.030585 |
| rank + radial / unit + radial | 5/5 → 4/5 | 4 | 2 / 2 | 0.999757 / 0.999894 | 1.108734 / 1.110121 |
| rank / original unit | 5/5 → 5/5 | 5 | 2 / 3 | 1.029945 / 1.029095 | 1.029945 / 1.029095 |
| original unit / clean unit | 5/5 → 5/5 | 5 | 2 / 3 | 1.001459 / 1.001448 | 1.001459 / 1.001448 |

There are **no gained solves**. Rank plus radial loses `OR30x100-0.50_9.dat-50`: unit plus radial solves it in **179.00 seconds**, while rank plus radial reaches **300 seconds at 3.09% gap**. All primary common-solved regressions are retained:

- Rank / clean unit: `_10` **135.37→141.05**, `_5` **116.86→143.39**, `_7` **293.14→293.52**. Gains are `_6` 188.08→171.75 and `_9` 190.03→189.87; the latter 0.16-second difference is not evidence of a meaningful rank gain.
- Rank plus radial / unit plus radial: `_10` **131.61→134.18** and `_6` **163.99→168.84**, plus the lost `_9` solve. `_5` improves 125.68→119.87 and `_7` 274.04→273.44.
- Diagnostic rank / original unit: `_10` **135.10→141.05**, `_5` **117.56→143.39**, `_9` **189.73→189.87** regress; `_6` and `_7` are faster. The small `_7` timing sign changes against the clean baseline, without an algorithmic claim.

Every planned record follows. `Unit / rank` counts installed rows, `Candidates / certified` counts rank-union work, and `Rounds / probes / captures` separates preparation events. Producer iteration counts omit some nested annotated-probe work; end-to-end solver seconds include all preparation.

| Case suffix | Arm | Status | Seconds | Gap % | Nodes | Unit / rank rows | Candidates / certified | Rounds / probes / captures | Selector LPs | Direct iterations | Prep seconds |
|---:|---|---|---:|---:|---:|---|---|---|---:|---:|---:|
| 10 | clean unit | Optimal | 135.37 | 0.00999 | 226,355 | 10 / 0 | 0 / 0 | 3 / 3 / 3 | 60 | 1567 | 0.1054 |
| 10 | rank | Optimal | 141.05 | 0.00999 | 211,263 | 10 / 2 | 155 / 9 | 3 / 3 / 3 | 61 | 1592 | 0.1030 |
| 10 | rank + radial | Optimal | 134.18 | 0.00999 | 232,543 | 15 / 3 | 529 / 13 | 3 / 3 / 3 | 100 | 1285 | 0.1029 |
| 10 | original unit | Optimal | 135.10 | 0.00999 | 226,355 | 10 / 0 | 0 / 0 | 3 / 3 / 3 | 60 | 1567 | 0.1024 |
| 10 | unit + radial | Optimal | 131.61 | 0.00999 | 226,201 | 15 / 0 | 0 / 0 | 3 / 3 / 3 | 100 | 1285 | 0.1013 |
| 5 | clean unit | Optimal | 116.86 | 0.00991 | 199,256 | 11 / 0 | 0 / 0 | 3 / 3 / 3 | 63 | 1668 | 0.1088 |
| 5 | rank | Optimal | 143.39 | 0.00991 | 242,410 | 11 / 3 | 66 / 3 | 3 / 3 / 3 | 63 | 1668 | 0.1074 |
| 5 | rank + radial | Optimal | 119.87 | 0.01 | 219,360 | 16 / 2 | 790 / 13 | 3 / 3 / 3 | 99 | 1405 | 0.1030 |
| 5 | original unit | Optimal | 117.56 | 0.00991 | 199,256 | 11 / 0 | 0 / 0 | 3 / 3 / 3 | 63 | 1668 | 0.1064 |
| 5 | unit + radial | Optimal | 125.68 | 0.00998 | 218,946 | 20 / 0 | 0 / 0 | 3 / 3 / 3 | 98 | 1378 | 0.1016 |
| 6 | clean unit | Optimal | 188.08 | 0.00989 | 305,696 | 11 / 0 | 0 / 0 | 3 / 3 / 3 | 63 | 1671 | 0.1079 |
| 6 | rank | Optimal | 171.75 | 0.00999 | 282,069 | 10 / 1 | 214 / 7 | 3 / 3 / 3 | 66 | 1602 | 0.1075 |
| 6 | rank + radial | Optimal | 168.84 | 0.00998 | 303,899 | 15 / 3 | 18 / 3 | 3 / 3 / 3 | 100 | 1400 | 0.1041 |
| 6 | original unit | Optimal | 188.49 | 0.00989 | 305,696 | 11 / 0 | 0 / 0 | 3 / 3 / 3 | 63 | 1671 | 0.1054 |
| 6 | unit + radial | Optimal | 163.99 | 0.00991 | 296,694 | 19 / 0 | 0 / 0 | 3 / 3 / 3 | 100 | 1362 | 0.1023 |
| 7 | clean unit | Optimal | 293.14 | 0.01 | 515,562 | 12 / 0 | 0 / 0 | 3 / 3 / 3 | 56 | 1453 | 0.1042 |
| 7 | rank | Optimal | 293.52 | 0.01 | 515,562 | 12 / 0 | 220 / 1 | 3 / 3 / 3 | 56 | 1453 | 0.1044 |
| 7 | rank + radial | Optimal | 273.44 | 0.00998 | 525,317 | 17 / 0 | 1135 / 0 | 3 / 3 / 3 | 44 | 822 | 0.0872 |
| 7 | original unit | Optimal | 293.94 | 0.01 | 515,562 | 12 / 0 | 0 / 0 | 3 / 3 / 3 | 56 | 1453 | 0.1064 |
| 7 | unit + radial | Optimal | 274.04 | 0.00992 | 524,861 | 20 / 0 | 0 / 0 | 2 / 2 / 2 | 49 | 720 | 0.0656 |
| 9 | clean unit | Optimal | 190.03 | 0.01 | 305,303 | 12 / 0 | 0 / 0 | 3 / 3 / 3 | 64 | 1661 | 0.1057 |
| 9 | rank | Optimal | 189.87 | 0.01 | 305,303 | 12 / 0 | 0 / 0 | 3 / 3 / 3 | 64 | 1661 | 0.1074 |
| 9 | rank + radial | TL | 300.00 | 3.09 | 566,069 | 17 / 3 | 23 / 3 | 3 / 3 / 3 | 85 | 1291 | 0.1028 |
| 9 | original unit | Optimal | 189.73 | 0.01 | 305,303 | 12 / 0 | 0 / 0 | 3 / 3 / 3 | 64 | 1661 | 0.1066 |
| 9 | unit + radial | Optimal | 179.00 | 0.00999 | 316,818 | 20 / 0 | 0 / 0 | 3 / 3 / 3 | 67 | 1041 | 0.0910 |

## What the frozen rank arm measures

The child forms rank-two inequalities from unions of three independently certified unit blocker clauses, requiring pairwise intersections and an empty triple intersection. Typed receiver-cap and donor-zero roles remain distinct; target rows have exact integer coefficients after cancellation. It submits no cached primal and changes no main branching rule. All accepted captures in these logs are `annotated-root-joint-primal`.

Installed rank rows are **six without radial** (2, 3, 1, 0, 0 on `_10`, `_5`, `_6`, `_7`, `_9`) and **11 with radial** (3, 2, 3, 0, 3). A certified triple candidate is not necessarily a violated, unique, delivered row; the table preserves those counts separately. The rank child reserves up to three slots within the shared 20-row cap. Thus this measures the bounded rank policy, including changed unit-row allocation, rather than adding rank rows to an otherwise fixed unit set. For example, radial `_7` delivers **17 unit rows and zero rank rows**, versus 20 unit rows in its comparator. Outcomes there cannot be attributed to an installed rank inequality.

After ordinary root separation, all five arms retain the same printed objective bounds within each radial setting: without radial, **17855.6, 18429.9, 17625.8, 18018.5, 18292.8** on `_10`, `_5`, `_6`, `_7`, `_9`; with radial, **23670.9, 24048.2, 22991.1, 23376.2, 23555.5**. This screen shows no additional printed root objective-bound gain from rank rows.

The frozen `35f939862` helper requires exact `y <= availability` in its guidance check. Accepted LP probes can retain tiny positive gate residuals after independent box clamping; those calls are conservatively refused before rank enumeration. This limits activation and does not make any delivered certificate invalid. Some zero candidate/delivery counts therefore cannot be interpreted as mathematical inability to separate the point. The later fixed helper accepts independently boxed guidance and is being evaluated under the separate `822…` slack/six-arm campaign. Those results are **not retroactive reruns or relabelings** of this frozen screen.

These are single-seed whole-cohort measurements. The strict guidance gate and row-slot reservation limit conclusions about a revised implementation, but they do not convert the measured slowdown or lost solve into positive evidence. Keep this complete negative result, including the clean-reference comparison, when evaluating the separately predefined future arms.
