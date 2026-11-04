# Corrected complete OR810: final portfolio and density-only results

Keep full AUTO and its current automatic admission. Forced density caps are useful and cheap, but do not replace the existing portfolio: NONE/AUTO/DENSITY-ONLY solve 624/650/631 of 810 cases. DENSITY gains 7 solves and loses 0 against NONE; against AUTO it gains 0 and loses 19. The existing methods and automatic admission remain in place.

## Complete three-arm comparison

All arms use native commit `f408ba96e0ec0f5cd60dd5718908a9388c5f1a65`, the same sealed executable and private library at `/home/tkleinert/bench-pins/lp-or810-sd-repair-f408ba96e`, the same 810 physical input pairs, seed 0, LP-LP, 300 seconds including preparation, jobs 3/thread 1, sequential arms. NONE/AUTO began October 29, 2026; DENSITY-ONLY began November 4, 2026. The separation of six calendar days remains a comparability limitation despite the common pin and settings. All 2430 records use the solver's `Timing` clock. No instance was removed after seeing its outcome.

| Cohort | Cases | Solved NONE/AUTO/DENSITY | AUTO/NONE s1/s10 | DENSITY/NONE s1/s10 | DENSITY/AUTO s1/s10 | DENSITY gain/loss vs NONE; AUTO |
|---|---:|---:|---:|---:|---:|---:|
| all | 810 | 624/650/631 | 0.579711/0.552623 | 0.791309/0.802814 | 1.424068/1.588905 | 7/0; 0/19 |
| resources=1 | 270 | 270/270/270 | 0.642089/0.610082 | 0.683112/0.705003 | 1.063890/1.155587 | 0/0; 0/0 |
| resources=2 | 90 | 80/90/82 | 0.352958/0.316258 | 0.783463/0.727460 | 2.575102/3.018555 | 2/0; 0/8 |
| resources=4 | 90 | 60/69/61 | 0.747002/0.665638 | 0.835155/0.787189 | 1.378603/2.491672 | 1/0; 0/8 |
| resources=5 | 90 | 55/61/58 | 0.639010/0.498086 | 0.791746/0.761804 | 1.355791/1.702465 | 3/0; 0/3 |
| resources=9 | 90 | 60/60/60 | 0.314858/0.239555 | 0.923107/0.901014 | 2.931818/3.761199 | 0/0; 0/0 |
| resources=15 | 90 | 39/40/40 | 0.932452/0.900348 | 0.882762/0.881684 | 0.949591/0.981110 | 1/0; 0/0 |
| resources=29 | 90 | 60/60/60 | 0.329424/0.266488 | 0.969027/1.095879 | 2.941576/4.112296 | 0/0; 0/0 |

Ratios are candidate/base shifted geometric-mean solver times on that pair's common solved set, at shifts 1 and 10; lower is faster. Each pair has its own denominator, so ratios from different pairwise common sets need not divide into one another. Overall common sets are 624 for AUTO/NONE, 624 for DENSITY/NONE, and 631 for DENSITY/AUTO. Faster/slower/equal counts on those sets are 377/208/39, 411/112/101, and 272/325/34 respectively. All statuses are Optimal or Time limit reached. “Optimal” uses the solver's stopping tolerance, not exact objective equality. Resource strata use the frozen AUX-minus-items estimate, verified against raw KF resource-row counts; filenames are not used as resource counts.

| Cohort | Cases | Solved NONE/AUTO/DENSITY | AUTO/NONE s1/s10 | DENSITY/NONE s1/s10 | DENSITY/AUTO s1/s10 | DENSITY gain/loss vs NONE; AUTO |
|---|---:|---:|---:|---:|---:|---:|
| items=100 | 270 | 219/230/221 | 0.686890/0.825686 | 0.830809/0.867158 | 1.247063/1.143728 | 2/0; 0/9 |
| items=250 | 270 | 210/210/210 | 0.504568/0.432078 | 0.774375/0.759526 | 1.534728/1.757846 | 0/0; 0/0 |
| items=500 | 270 | 195/210/200 | 0.561295/0.485595 | 0.768474/0.794622 | 1.500635/1.916089 | 5/0; 0/10 |
| rho=0.25 | 270 | 110/130/113 | 0.230214/0.240309 | 0.923306/0.905235 | 4.412362/4.746943 | 3/0; 0/17 |
| rho=0.50 | 270 | 244/250/248 | 0.481480/0.543438 | 0.683730/0.749350 | 1.437586/1.420842 | 4/0; 0/2 |
| rho=0.75 | 270 | 270/270/270 | 1.978856/2.332350 | 0.871885/0.844271 | 0.440601/0.361983 | 0/0; 0/0 |

The resource/item/rho cross-strata are retained in [comparisons.csv](comparisons.csv) and [summary.json](summary.json): all 97 frozen strata, all 3 comparisons, plus the overall comparisons. CSV/JSON retain the source numerical values, exact gained/lost names, common-set sizes, and status/timing summaries. [per-instance.csv](per-instance.csv) retains all 2430 outcomes with log hashes, raw metadata and producer counts. Full source analyses and raw logs remain in the sealed evidence archive.

## Actual admission and producer coverage

This 810-case packing-only profile **forces** `HBS_DENSITY_RESOURCE_PRICE_BOUND=1`, disables critical/vector/radial automatic families and cached vector primals, and delivers 6030 caps on all 810 cases. Every case's cap count equals its raw resource-row count: 270/180/360/450/810/1350/2610 caps in resource 1/2/4/5/9/15/29 strata. There are 0 auxiliary LP solves and 1.921974852 seconds of density preparation in total. The coefficient detector accepts all 810 cases under this forced profile; current AUTO retains its narrower automatic admission.

Current AUTO density admission remains strict canonical packing, at least 3 resources, at most 128 items, 32 resources and 64 leader budgets, LP-LP/native backend. In this census AUTO publishes 1860 density caps on 150 cases, all with 100 items and resources 4/5/9/15/29. The force-only extension admits 1/2 resources and larger models up to 2000 items. Legacy methods, ordinary heuristics, and the AUTO vector cached-primal companions on resource 4/5 remain present. Exact flags and unchanged common experimental exclusions are in [run-parameters.json](run-parameters.json) and the [execution freeze](execution-freeze.json).

AUTO installs 270 critical-price objective rows on resource 1 (76695 auxiliary solves, 180.373108376 seconds); 270 vector-price rows on resources 2/4/5 (1049529 auxiliary solves, 3120.884067380 seconds); and 118 radial rows from 180 attempts on resource 9/29 (62 certificate refusals, 7946 auxiliary solves, 12.616717430 seconds). These preparation times are already charged to the end-to-end clocks. Density's low preparation cost does not establish equivalent pruning or proof strength. AUTO is a portfolio measurement including cached primals, not isolated cut attribution.

## Negative findings and controlled confirmation

All 19 DENSITY losses against AUTO occur on resource 2/4/5, split 8/8/3. Resource 1 remains 270/270/270 solved, but DENSITY is slower than AUTO on the common aggregate. Resources 9/29 retain the same solve counts while DENSITY/AUTO shift 10 ratios are 3.761199/4.112296. AUTO's negatives remain visible: among common solves it is slower on 208 cases, and the rho 0.75 stratum has AUTO/NONE ratios 1.978856/2.332350. DENSITY beats AUTO there with 0.440601/0.361983. This post-outcome rho observation is not a structural default-cohort selection rule.

The two largest absolute AUTO common-case regressions versus NONE are `OR5x250-0.25_3.dat-50` (36.83→65.15 seconds) and `OR5x250-0.25_5.dat-50` (34.72→58.03 seconds). One vector search, `OR5x100-0.25_10.dat-0`, reports “HiGHS rejected auxiliary solve”; guarded search failure retains previously certified conservative coverage, and its final timeout has no numerical/reference flag. This diagnostic is preserved in the full evidence.

Two postselected negative-replacement cases were confirmed on November 4 on the same pin and inputs, on an idle machine with jobs 1/thread 1 and a 300 second limit, in order AUTO seed 0, DENSITY seed 0, DENSITY seed 1, AUTO seed 1. All 8 records complete with 0 flags; 12 seed 1 actual-profile preflights pass. These targeted diagnostics confirm the selected performance gaps and are not a population speed estimate. Original seed 0 population times were 1.81/5.85 seconds for AUTO versus 300 seconds for DENSITY, with NONE also timing out on both cases.

| Case | Raw resources | Seed | AUTO status/time | DENSITY status/time/gap |
|---|---:|---:|---|---|
| OR5x500-0.25_9.dat-50 | 2 | 0 | Optimal, 1.83s | Time limit reached, 300.00s, 1.96% |
| OR5x500-0.25_9.dat-50 | 2 | 1 | Optimal, 1.81s | Time limit reached, 300.00s, 1.44% |
| OR5x100-0.25_1.dat-0 | 4 | 0 | Optimal, 5.84s | Time limit reached, 300.00s, 2.71% |
| OR5x100-0.25_1.dat-0 | 4 | 1 | Optimal, 5.84s | Time limit reached, 300.00s, 1.33% |

All four DENSITY repeat incumbents equal AUTO's reported incumbents at printed precision; the remaining difference is proof progress. The resource 4 AUTO arm also prepares a cached primal, so its advantage cannot be attributed solely to a vector row. [Controlled-repeat analysis](controlled-repeat-analysis.json) preserves every parsed record, diagnostics and log hash; [freeze](controlled-repeat-freeze.json), [parameters](controlled-repeat-parameters.json), and [seed 1 preflights](controlled-repeat-seed1-preflight.json) preserve the actual matched settings. The selected cases confirm that removing the older machinery is unsupported.

Expanded forced coverage gives two new resource 2 and three new resource 5 solves over NONE; it gives no additional solve in the expanded resource 9/15/29 cohorts. Some higher-resource and larger-model times improve, others regress. DENSITY versus AUTO also removes portfolio components, so the data do not establish how AUTO plus widened density would behave. Automatic admission stays unchanged because that combined configuration was not measured.

## Correctness, references and evidence

[Integrity](integrity.json) retains 2430/2430 completed logs, 810 unique cases, 2430 pair-case checks across 3 pairs, 18 preflight passes and 0 correctness/status/reference flags. Both original false-infeasibility regressions now solve optimally in all 3 arms with matching primal/dual values: `OR30x500-0.75_5.dat-0`=46638.4984424 and `OR5x100-0.75_1.dat-50`=12366.181581. Native repair validation passed 255 bilevel tests, 116 ordinary cases with 2071 assertions, 1 CAPI test and 24 focused checks, mip-lp, forced density, AUTO equivalence, SD delivery and original regressions; validation provenance is hash-bound.

An independent [exact replay](verify-or810-density-exact.py) checks the original AUX/MPS files for all 810 canonical packing structures, positive profits/capacities, leader/follower bounds, gate bijection, nonnegative leader budgets, objective compatibility, input hashes, and resource AUX-row/native-column mapping. For all 6030 native caps it reconstructs the printed 17-digit cap as its exact binary64 fraction and checks `sum(F_i for p_i > M*F_i) <= printed_high_load_upper < b` with exact fractions. Raw profits, resource coefficients and capacities are also checked to be binary-exact. All certificates pass, including a rejected zero-cap negative control. The [6030 proof records](density-exact-replay.json) and [replay provenance](density-exact-replay-provenance.json) preserve every exact strict margin, the original executed-script SHA-256 and proof SHA-256. This independently validates the recorded cap inequalities and their raw structural bindings; it does not independently certify every global optimum or a performance gain.

The [original executed verifier](verify-or810-density-exact.executed.py) is retained byte-for-byte. The reusable verifier changes only path plumbing: repository location is derived from the script, `--campaign` selects the campaign root, and optional `--output` selects the JSON destination. The certificate computation is byte-identical to the executed version. AST, `--help`, proof-count and exact-fraction output checks pass; the full raw replay was not repeated after this path-only adaptation. Run only while timing measurements are idle, and use ordinary Python without `-O` because assertions perform the checks:

```bash
python3 research/lp-lp-cuts/results/or810_corrected_full_results/verify-or810-density-exact.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --output /tmp/or810-density-exact-replay.json
```

The original defective-SD-delivery full census remains quarantined, retained as failure evidence, and excluded from accepted comparisons/reference endpoints. The SD aggregate delivery repair affects NONE as well, so no original NONE measurements were reused. Neither a zero-flag paired comparison nor internal agreement proves full mathematical correctness independently.

All 810 cases have historical finite reference intervals; 642 have at least one historical optimal result and 168 have intervals only. SOS1-KKT evidence covers 61 cases. Historical exact-name membership lacks input hashes, duplicated database rows do not add independent evidence, and no full 810 independent CPLEX certification was run. Explicit invalid-tagged evidence remains retained/rejected, including 246 invalid-tagged rows; no outcome-based filtering clears flags. The historical collection and supplemented intervals are fully retained in the source analysis; [summary.json](summary.json) records coverage and exclusions.

The [complete postprocess record](postprocess-complete.json) reports a clear 2430-log archive, 56349398 bytes, SHA-256 `89093a9ccf3be209880c973c3134088c0411f3e3664e7f5f5d996d0b4ceb9e28`. The archive hash was independently checked while writing this report. [Archive manifest](archive-manifest.json) and [provenance](provenance.json) identify original paths and hashes, prospective plan/input bindings, exact analyses, native validation and quarantine review. The earlier archive `source.txt` filename expectation was repaired in bookkeeping without changing the sealed native pin, logs, measurements or flags.

[Evaluation finalization](evaluation-finalization.json) records the committed 4058 quiet logs, nine parameter/provenance records, complete history reconciliation, and the 517-run/93334-instance static export. All 282 canonical historical runs and 226 task-only histories are preserved. The canonical database remains unchanged. Implementation and results are pushed on the dedicated branches in [solver PR48](https://github.com/thkleinert/highs-bilevel/pull/48) and [evaluation PR4](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4). Existing prospective, paired, validation and quarantined reports remain intact.


## AUTO exit gaps on the 160 timeouts

The [complete timeout table](auto-unsolved-gaps.csv) retains final primal/dual bounds, gaps, nodes, phase times, producer rows and packing-only comparison gaps for every timeout. [Summary](auto-unsolved-gap-summary.json): mean gap 20.2224%, median 24.87%, range 0.0149–100%; 13 of 160 are at most 1%, and 42 are at most 5%. All 160 have feasible incumbents. Gaps use the final printed solver report, with stopping tolerance 0.01%.

| Resources | Timeouts | Median gap | Maximum gap |
|---:|---:|---:|---:|
|4|21|1.95%|5.15%|
|5|29|3.11%|7.32%|
|9|30|28.08%|29.96%|
|15|50|27.935%|100%|
|29|30|28.485%|100%|

All 1/2-resource cases solve. Of the timeouts, 140 have rho 0.25 and 20 have rho 0.50; none have rho 0.75. Fifty unresolved 4/5-resource cases receive vector objective rows but their price searches stop before completing coverage: 49 reach preparation limits and one reports a guarded auxiliary-solve rejection. Individual resource-dual caps do not close the joint complementarity relaxation. Eighty unresolved 250/500-item high-resource cases receive none of these new producer rows: density AUTO is limited to 128 items, and radial rows require their guarded certificate to close the gap. Ordinary SD/complementarity machinery still runs.

Five 500-item cases retain dual bound 0 and 100% gap under current AUTO. The widened packing-only arm reduces those five gaps to 28.96–30.76%, but does not solve them. This identifies a coverage limitation and motivates a future controlled full-AUTO-plus-large-density experiment, rather than treating packing-only as a replacement.

An illustrative 9-resource case, OR10x100-0.25_1.dat-0, has incumbent 18871.58234 by 3 seconds. After 635783 nodes at 300 seconds its lower bound is 14302.40507, leaving 24.21% gap. Proof progress is slow despite a good incumbent. Among 21 timeouts with historical optimal status evidence, AUTO's incumbents differ from the historical feasible upper bounds by at most 0.005657%; this does not independently certify all other optima.

Two 29-resource cases, OR30x250-0.25_2.dat-0 and OR30x250-0.25_4.dat-0, use 299.8 seconds at the root and process 0 tree nodes. Their logs attribute nearly all of this time to PADM. The documented heuristic pool is soft and checked between engines; under deterministic effort budgeting its 15 second nominal pool is not a 15 second hard wall stop. This is a separate budget-allocation problem to investigate, not a cut-validity failure.
