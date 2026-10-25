# Complete OR35 automatic higher-resource census

The frozen automatic policy solves **35/35** selected OR cases, versus **32/35** with the price and radial parents disabled. It gains both four-resource cases and the hard five-resource case, with no lost solve. On the 32 common solves, candidate/control shifted geometric mean ratios are **0.385326** (shift 1) and **0.525139** (shift 10): 29 are faster and three are slower. The higher-resource four/five-resource comparison includes a certified cached primal as well as a bound row; it is not a cut-only result. The five 15-resource cases activate no new producer and provide no evidence for expanding automatic activation to that family.

## Scope and independently checked provenance

This is the complete predefined 35-case OR census, seed 0, 300 seconds including preparation and certification, three concurrent single-thread jobs, with configurations run sequentially. Both arms use source `c941b6cc7727680aec3e17ebcee9b2c01473c8b7` and `/home/tkleinert/bench-pins/lp-price-mixing-auto-c941b6cc7/highs-bilevel`. The source sidecar identifies the validated Release build; its embedded build hash predates the source commit. The saved validation logs finish with 217/217 bilevel and 15/15 focused LP/MIP/automatic controls passing.

This report independently rehashed all eight entries in the private pin manifest and all 80 entries in the input manifest (70 OR35 model/auxiliary files plus the ten files in the five-case OR15 subset). Every hash matches. Forced `LD_LIBRARY_PATH` plus `ldd` resolves `libhighs.so.1` to the same private pin. The executable hash is `1d3d7e588c50ec7562d3d941c220efaf0a8934ad9aa097c939ae2cd5a20e7922`; the library hash is `c38f2816d451c8422d502df2f9b13539d815891d2a90dfc53904d3ff41c687b0`.

All **70/70** expected raw logs have completion footers, solver timing and the expected terminal status/exit code. All **12/12** actual-configuration known-objective preflights pass. The saved analysis has zero status/reference flags and zero pair flags. Timings below use the final solver `Timing` clock in every log. The [analysis](../results/or35_auto_high/analysis.json), [integrity audit](../results/or35_auto_high/integrity.json), [input manifest](../results/or35_auto_high/input-manifests.json), [protocol](../results/or35_auto_high/protocol.md), [pin metadata](../results/or35_auto_high/pin/) and [unabridged configuration table](../results/or35_auto_high/per-instance-table.md) retain the evidence. The protocol's “timing is active” line is historical launch text; all logs are now complete and finalized.

A read-only query of the actual campaign evaluation database, `/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/evaluation-worktree/results/runs.db`, returned **362 distinct run labels across 319 distinct result directories on 2026-10-25** (`count(*)=362`, `count(distinct label)=362`, `count(distinct dirname)=319`). Multi-arm directories account for the different denominators; the historical finalizer's count of 319 referred to directories. The latest six labels contain these two census runs and the four completed direct-mixing runs. The parent campaign's preservation audit confirms all 282 previously live labels across 239 live directories are retained, with zero missing labels. This report makes no database or dashboard changes.

## Activation census from every raw automatic log

The automatic arm deliberately leaves `HBS_CRITICAL_PRICE_BOUND`, `HBS_VECTOR_PRICE_BOUND`, `HBS_VECTOR_PRICE_PRIMAL`, `HBS_RADIAL_POLICY_BOUND` and vector effort/compact children **unset**. The paired control explicitly sets all four parents/primal flags to zero. Both arms explicitly disable the experimental response, packing, radial/CGLP/maximality/direct-mixing and auxiliary simplex-mixing methods. No instance-name list controls activation.

| Detected follower resources | Cases | Delivered rows | Cached primal observed | Effective preparation policy |
|---:|---:|---:|---|---|
| 1 | 13 | 13 critical-price | none | complete scalar-price scan, certified global objective row |
| 2 | 8 | 8 vector-price | none | row=1, primal=0, compact=0, 10 seconds, work scale 1 |
| 4 | 2 | 2 vector-price | 2 cached, registered, submitted and credited | row=1, primal=1, compact=0, 30 seconds, work scale 1 |
| 5 | 6 | 6 vector-price | 6 cached, registered, submitted and credited | row=1, primal=1, compact=1, 60 seconds, work scale 10 |
| 15 | 5 | 0 | none | no automatic higher-resource price policy; radial single-budget gate not met |
| 29 | 1 | 1 radial | none | `automatic_exact=1`, early delivery, all 30/30 radial branches certified |

In total, 30 of 35 automatic logs install one new objective-bound row: **13 critical, 16 vector and one radial**. All eight higher-resource cached candidates have `cached=1 registered=1`, `submitted=1 route=primal status=queued` and a credited `vector-price-primal` root-heuristic entry. Submission uses the ordinary bilevel completion/certification sink. The other 27 cases have no cached-primal submission. All 35 controls install zero rows from these methods and register zero cached price candidates. No experimental producer fires in either arm.

Observed producer times are 0.225420–2.025580 seconds for critical price, 0.681461–50.062500 seconds for vector price and 0.196057 seconds for exact radial. The logged policy allowance is a ceiling, not consumed time. The compact five-resource logs show `max_boxes=50000`, `max_lps=200000`, versus 5000/20000 for the original formulation; `simplex_mixing=0` throughout. The radial case prints upper=lower=106655 and closes the separately guarded continuous-leader gap before delivery. “Exact” refers to the certified 1e-4 relative gap criterion, not symbolic equality of the rounded values.

The resource counts above are counts detected from model structure, cross-checked against the printed follower rows minus bijective gate rows. `OR10…` and `OR30…` in a filename are not those counts. Source inspection of [the price policy](../../../highs/bilevel/core/packing_cut_policy.cpp), [the coefficient detector](../../../highs/bilevel/core/vector_price_bound.cpp) and [radial guards](../../../highs/bilevel/core/radial_policy_bound.cpp) confirms selection by coefficients, positive packing/gating structure, resource/budget counts and relaxation mode. The radial rule requires a strict single-leader-budget packing model with more than five follower resources and a certified closed gap; there is no resource-29 or filename gate.

## Complete group performance and gained/lost solves

Seconds below are control / automatic shifted geometric means on the **common solved cases within each row**. Ratios are automatic/control; below one favors automatic. “Optimal” uses the solver's 0.01% relative gap tolerance. Four-resource has no common solve, so its common-subset means and ratios are undefined.

| Resources | Cases | Solved control → automatic | Gained / lost | Common | Faster / slower | Shift 1 seconds | Shift 10 seconds | Ratio shift 1 / 10 |
|---|---:|---|---|---:|---|---|---|---|
| 1 | 13 | 13/13 → 13/13 | 0 / 0 | 13 | 13 / 0 | 3.4153 / 0.9613 | 3.5007 / 1.0678 | 0.281462 / 0.305025 |
| 2 | 8 | 8/8 → 8/8 | 0 / 0 | 8 | 8 / 0 | 13.1838 / 3.6552 | 13.7316 / 4.0989 | 0.277250 / 0.298502 |
| 4 | 2 | 0/2 → 2/2 | 2 / 0 | 0 | 0 / 0 | n/a | n/a | n/a |
| 5 | 6 | 5/6 → 6/6 | 1 / 0 | 5 | 5 / 0 | 74.3296 / 20.4671 | 80.2210 / 21.4345 | 0.275356 / 0.267193 |
| 15 | 5 | 5/5 → 5/5 | 0 / 0 | 5 | 2 / 3 | 179.0245 / 178.9208 | 179.3422 / 179.2329 | 0.999421 / 0.999391 |
| 29 | 1 | 1/1 → 1/1 | 0 / 0 | 1 | 1 / 0 | 9.7100 / 0.6200 | 9.7100 / 0.6200 | 0.063852 / 0.063852 |
| All | 35 | 32/35 → 35/35 | 3 / 0 | 32 | 29 / 3 | 15.8972 / 6.1256 | 21.9768 / 11.5409 | 0.385326 / 0.525139 |

The gained cases are `OR5x100-0.25_5.dat-0` (300-second control, 7.42% gap → 11.42 seconds), `OR5x100-0.25_7.dat-0` (300 seconds, 3.29% gap → 8.25 seconds), and `OR10x500-0.50_10.dat-50` (300 seconds, 1.46% gap → 50.24 seconds). There are no lost cases. These three gains are excluded from the common-solved overall means and remain explicit here.

## Every case, including every regression

All automatic cases finish Optimal. `TL` denotes a completed 300-second time-limit run. Nodes are control / automatic. Every faster/slower label below is descriptive for this single paired seed, including very small wall-clock differences.

| Instance | Resources | Automatic mechanism | Control seconds | Automatic seconds | Nodes control / automatic | Outcome |
|---|---:|---|---:|---:|---|---|
| OR10x500-0.25_2.dat-100 | 1 | critical row | 2.91 | 0.77 | 483 / 1 | faster |
| OR10x500-0.25_5.dat-100 | 1 | critical row | 2.96 | 0.66 | 443 / 1 | faster |
| OR10x500-0.25_9.dat-100 | 1 | critical row | 2.89 | 0.71 | 449 / 1 | faster |
| OR30x500-0.25_1.dat-100 | 1 | critical row | 5.69 | 2.22 | 583 / 1 | faster |
| OR30x500-0.25_10.dat-100 | 1 | critical row | 4.33 | 2.02 | 456 / 1 | faster |
| OR30x500-0.25_2.dat-100 | 1 | critical row | 4.54 | 2.06 | 459 / 1 | faster |
| OR30x500-0.25_4.dat-100 | 1 | critical row | 5.26 | 2.10 | 581 / 1 | faster |
| OR30x500-0.25_8.dat-100 | 1 | critical row | 4.76 | 1.82 | 441 / 1 | faster |
| OR5x500-0.25_10.dat-100 | 1 | critical row | 2.75 | 0.35 | 469 / 1 | faster |
| OR5x500-0.25_2.dat-100 | 1 | critical row | 2.56 | 0.37 | 463 / 1 | faster |
| OR5x500-0.25_3.dat-100 | 1 | critical row | 2.51 | 0.38 | 441 / 1 | faster |
| OR5x500-0.25_4.dat-100 | 1 | critical row | 2.33 | 0.38 | 442 / 1 | faster |
| OR5x500-0.25_6.dat-100 | 1 | critical row | 2.62 | 0.38 | 468 / 1 | faster |
| OR5x250-0.25_2.dat-50 | 2 | vector row | 43.11 | 0.74 | 18,275 / 1 | faster |
| OR5x500-0.50_1.dat-50 | 2 | vector row | 14.18 | 1.69 | 2,069 / 1 | faster |
| OR5x500-0.50_10.dat-50 | 2 | vector row | 12.40 | 5.24 | 1,752 / 395 | faster |
| OR5x500-0.50_2.dat-50 | 2 | vector row | 14.63 | 5.61 | 2,069 / 554 | faster |
| OR5x500-0.50_3.dat-50 | 2 | vector row | 9.77 | 1.79 | 1,237 / 1 | faster |
| OR5x500-0.50_6.dat-50 | 2 | vector row | 8.28 | 6.46 | 778 / 960 | faster |
| OR5x500-0.50_7.dat-50 | 2 | vector row | 10.56 | 6.72 | 1,132 / 971 | faster |
| OR5x500-0.50_9.dat-50 | 2 | vector row | 9.11 | 6.11 | 1,163 / 649 | faster |
| OR5x100-0.25_5.dat-0 | 4 | vector + cached primal | 300.00 TL | 11.42 | 754,942 / 1 | gained |
| OR5x100-0.25_7.dat-0 | 4 | vector + cached primal | 300.00 TL | 8.25 | 788,432 / 1 | gained |
| OR10x250-0.50_1.dat-50 | 5 | compact vector + cached primal | 17.40 | 9.67 | 6,634 / 1 | faster |
| OR10x250-0.50_2.dat-50 | 5 | compact vector + cached primal | 19.83 | 10.63 | 8,541 / 1 | faster |
| OR10x500-0.50_10.dat-50 | 5 | compact vector + cached primal | 300.00 TL | 50.24 | 42,050 / 1 | gained |
| OR10x500-0.50_2.dat-50 | 5 | compact vector + cached primal | 234.02 | 38.14 | 28,133 / 1 | faster |
| OR10x500-0.50_8.dat-50 | 5 | compact vector + cached primal | 175.64 | 29.23 | 21,343 / 1 | faster |
| OR10x500-0.50_9.dat-50 | 5 | compact vector + cached primal | 151.45 | 30.05 | 21,497 / 1 | faster |
| OR30x100-0.50_10.dat-50 | 15 | none | 141.99 | 142.12 | 218,093 / 218,093 | slower |
| OR30x100-0.50_5.dat-50 | 15 | none | 139.44 | 139.77 | 239,792 / 239,792 | slower |
| OR30x100-0.50_6.dat-50 | 15 | none | 159.53 | 159.86 | 290,494 / 290,494 | slower |
| OR30x100-0.50_7.dat-50 | 15 | none | 299.98 | 298.74 | 530,676 / 530,676 | faster |
| OR30x100-0.50_9.dat-50 | 15 | none | 193.88 | 193.09 | 322,138 / 322,138 | faster |
| OR30x500-0.50_5.dat-0 | 29 | exact radial row | 9.71 | 0.62 | 484 / 1 | faster |

All three regressions are in the inactive 15-resource family: `_10` 141.99→142.12 (+0.13 seconds), `_5` 139.44→139.77 (+0.33), and `_6` 159.53→159.86 (+0.33). Its other two runs are marginally faster. Every 15-resource paired node count is identical. These timing differences do not establish a new solver effect or a family speedup; the all-five ratio is effectively one. No regression is removed from the aggregate.

## Supported scope and exclusions

This complete census supports the current structural automatic LP-LP policy on the selected OR population, together with the earlier repeated four/five-resource cohorts. It does not establish unseen-family coverage or an automatic 15-resource method. The four/five-resource gains measure the joint **bound + certified cached-primal** behavior and cannot be attributed to cuts alone. No branching rule is changed.

The automatic four/five-resource presets and automatic exact-radial path require LP-LP and refuse automatic MIP-LP activation. The established two-resource and critical-price lower-bound behavior remains valid in MIP-LP; explicit broader manual lower-bound requests retain their separately guarded behavior. Cached primal registration refuses integer targets. Explicit parent/child settings retain their documented overrides: parent=0 disables the automatic row/primal path unless an explicit primal-only request is made; explicit parent=1 uses legacy row-only defaults unless primal is explicitly requested. Experimental direct price mixing and auxiliary simplex mixing remain default-off. The five-case direct-mixing comparison is reported separately in [the direct timing report](DIRECT_PRICE_MIXING_TIMING_REPORT.md).
