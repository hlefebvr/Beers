# Independent review of bounded resource-price screens

All seven competitive-cap cases and all 105 density rows are retained. Independent rational recomputation verifies 14 competitive certificates and 105 strict-capacity density certificates. Replaying both original artifacts also passes, using zero new LP calls. This review establishes certificate validity and comparative bound strength only; it makes no native delivery, main-root-bound or runtime claim.

## Competitive cap: seven selected outcomes

The completed screen used 14 LP calls in 1.7587 seconds; these are bounded research-screen preparation measurements, not main-solver performance. Every chosen cap is below both the recorded all-follower packing cap and an independently checked full-box feasible follower profit. The latter is a lower bound on the ideal full-box optimum, so this proves strict improvement over even an ideal full-box aggregate cap on all seven cases.

The competitive cap preserves every globally optimal solution in the strict zero-sum domain; it need not preserve every feasible leader/KKT point. A feasible leader witness and nonnegative price vector yield z* <= phi(1-x_witness) <= U and hence b*lambda <= z* <= U at global optima. Leader feasibility and the upper certificate were recomputed exactly for both saved candidates in every case. This restricted scope must not be silently inherited by an unconditional cut producer.

| Case | Stored reference interval | Chosen cap U | Full-box feasible profit | Recorded all-follower cap | U / recorded cap | U / full-box lower |
|---|---:|---:|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | [26732.1394, 26734.7615] | 29772.282 | 34469.6247 | 43069.6033 | 0.691260 | 0.863725 |
| OR30x100-0.50_5.dat-50 | [27390.701, 27393.437] | 31269.9618 | 34477.158 | 42254.9369 | 0.740031 | 0.906976 |
| OR30x100-0.50_6.dat-50 | [26440.3731, 26443.0021] | 28578.0058 | 34207.1516 | 42381.4786 | 0.674304 | 0.835440 |
| OR30x100-0.50_7.dat-50 | [27124.3969, 27127.1029] | 30611.9877 | 34765.0161 | 43327.9906 | 0.706518 | 0.880540 |
| OR30x100-0.50_9.dat-50 | [27629.8217, 27632.5769] | 30683.7719 | 34866.6379 | 43598.0759 | 0.703787 | 0.880032 |
| pb6.dat-50 | [667.908278, 667.968889] | 726.483239 | 806.042474 | 972.727844 | 0.746851 | 0.901296 |
| sento1.dat-50 | [1086.80623, 1086.91423] | 1093.82088 | 2746.62404 | 7968.72784 | 0.137264 | 0.398242 |

All selected caps exceed even the upper end of the inherited native proof/feasible reference interval. Ratios U/reference-upper range from 1.006354 (sento1) to 1.141513 (OR5). Thus no selected cap contradicts those references, and none is claimed to be an exact optimum. The field name `recorded_independent_reference_lower` means a separately recorded reference, not an independent algorithmic proof: these tight brackets inherit native solver evidence, with printed precision, as documented in the CAP84 audit. The chosen caps are 13.7264% to 74.6851% of the recorded all-follower cap and 39.8242% to 90.6976% of the saved full-box feasible profit.

## Density bounds: all 105 rows

The zero-LP scan completed seven cases and 105 resources in 1.7730 seconds. Independent recomputation checks the canonical model, feasible full-box q, every exact binary64 bound M, the strict high-profit item set H={i:p_i>M*F_ri}, and sum(F_ri:i in H)<b_r. All 105 rows pass. Under the stated KKT premises, lambda_r>M would force every positive y item into H, leaving insufficient capacity for the resource row to bind; this contradicts positive resource-dual complementarity. The bound therefore holds for every follower-optimal KKT representation at every unit-box availability.

All 105 individual density bounds are smaller than the recorded box and packing cap bounds U/b_r by more than 1e-6, and smaller than the independently checked feasible full-box profit divided by b_r. Therefore each improves on the individual bound implied by even an ideal full-box aggregate cap. This does not prove that a collection of individual bounds dominates the aggregate row sum(b_r*lambda_r)<=U: the aggregate also limits their combined cost. It also does not compare identical validity domains with the global-optimum-only competitive cap.

| Case | Density M / (recorded packing cap / b_r), min..max | Interval diagnostic accepts / 15 |
|---|---:|---:|
| OR30x100-0.50_10.dat-50 | 0.577734 .. 0.655723 | 9 |
| OR30x100-0.50_5.dat-50 | 0.585150 .. 0.681328 | 8 |
| OR30x100-0.50_6.dat-50 | 0.573339 .. 0.694227 | 10 |
| OR30x100-0.50_7.dat-50 | 0.555886 .. 0.678474 | 8 |
| OR30x100-0.50_9.dat-50 | 0.591827 .. 0.697003 | 10 |
| pb6.dat-50 | 0.246555 .. 0.669578 | 8 |
| sento1.dat-50 | 0.063332 .. 0.187109 | 10 |

Across all rows the ratio is 0.063332 to 0.697003. The conservative outward-interval diagnostic accepts only 63/105 rows; all 42 refusals remain visible in [the 105-row table](all-density-rows.md). Exact rational certificates remain valid for all 105, but this diagnostic does not establish a future native floating implementation will accept every row unchanged. Native integration and its tests are a separate task. This is known continuous-knapsack dual-bound machinery, not a novelty claim.

## Complete evidence and earlier failures

The original complete screens are retained without filtering: [competitive cap](../competitive-resource-cap-screen.json) and [density bound](../density-resource-dual-bound-screen.json). [review.json](review.json) contains all independently recomputed 105 rows and seven cap comparisons; [review_exact.py](review_exact.py) reproduces these without importing an LP solver. Both original replays passed (14/14 competitive and 105/105 density), with zero LP calls. Screen completion manifests match their SHA-256 hashes.

The [evidence archive](archive-manifest.json) retains 59 controller/core-validation files with source and archive SHA-256, including all successful controller logs, all initial failure markers, the schema-adapter failure traceback, core-v2 old/fixed-control traces and full validation logs, source hashes, patches and build provenance. Log/patch compression preserves original bytes. No binary payloads are archived.

The first controller attempts stopped at prerequisites: the initial core gate failed before either screen could perform numerical work. After the meaningful core-v2 regression succeeded, the competitive controller still stopped before LP construction because the old frozen screen expected the exact status string `failing control observed; corrected focused and full suites pass; no new timing`, while the successful v2 metadata used `meaningful OLD consumption control fails; fixed focused and full suites pass; no new timing`. The downstream density gate also stopped. These were zero-LP pre-compute failures, not failed numerical screens. Both initial failure directories and both schema-adapter failure directories are retained.

The authoritative core-v2 evidence observes the old consumption selector fail (exit 8), the corrected focused control pass, and configure/build, all 238 hbs cases, 116 ordinary cases/2071 assertions, C API and diff check pass. Its original status text remains in the v2 archive. The stable core path carries the standardized status expected by the older frozen plans, alongside the v2 evidence; both copies are archived so that the adapter is explicit rather than a rewritten history. Build provenance requires a final HEAD rebuild before any performance pin. None of these core checks launches a new timing campaign.

Frozen density source/documents and screen-ready manifests were left unchanged. The separate native implementation owns its source freeze and validation. No screen result here authorizes activation or supports a runtime/root-bound claim.
