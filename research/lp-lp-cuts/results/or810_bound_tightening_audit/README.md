# OR810 bound-tightening audit

This read-only follow-up inspects all 2430 corrected primary quiet logs and
launches no native solves or builds. The [audit](sd-delivery-audit.json)
checks every log against its SHA-256 in the accepted final analysis. The
[script](../../scripts/audit_or810_sd_delivery.py) records final bounds,
printed root relaxation, nodes and full SD verdict for all 810 cases in
each arm. It does not reuse the quarantined original census.

## Conservative SD delivery refusals

| Arm | SD batch refusals | Optimal among refusals | Timeouts among refusals |
|---|---:|---:|---:|
| NONE | 21 | 14 | 7 |
| AUTO | 11 | 4 | 7 |
| DENSITY-ONLY | 6 | 1 | 5 |

All five AUTO cases with final dual bound zero and 100% gap refuse the SD
row batch and start with printed root relaxation zero. The other two AUTO
timeout refusals are `OR30x100-0.25_3.dat-50` (39.67% exit gap) and
`OR30x250-0.25_8.dat-50` (47.02%). The original transactional repair is
working as intended: the temporary model containing an uncertified
coefficient-truncated row is discarded. These are weak-bound outcomes,
not evidence that the corrected runs adopt an invalid row.

Packing-only reduces the five 100% AUTO gaps to 28.96–30.76%, but it creates
different SD refusals: `OR30x250-0.25_10.dat-0` (53.50%),
`OR30x250-0.25_9.dat-0` (54.98%), `OR30x250-0.25_4.dat-50` (42.47%) and
`OR30x500-0.25_5.dat-50` (90.33%). The packing-only arm also has a refusal
on solved `OR30x500-0.50_1.dat-0`. Expanded packing therefore does not
eliminate the SD numerical-delivery issue uniformly. The different arm
settings can change the EF solution and aggregate, not just add a cap row.

The four AUTO refusal cases that still solve provide useful regression
controls, including both earlier false-infeasibility cases. Keeping all
these cases is preferable to testing only the five worst gaps.

## Source mechanism and candidate remedy

[`sdAggregateBlock`](../../../../highs/mip/HighsSdRootAggregate.cpp) assembles
the dual aggregate, then safely drops tiny coefficients only below `1e-11`
and only when finite box compensation is available. Tiny coefficients on
free or one-sided-unbounded columns can legitimately remain. The ordinary
HiGHS insertion defaults treat absolute matrix values at most `1e-9` as
zero and values at least `1e15` as infinite; see
[`HighsOptions.h`](../../../../highs/lp_data/HighsOptions.h).
Consequently, a retained aggregate can be mathematically supported by the
existing derivation yet unrepresentable without truncation at the current
insertion scale. The wrapper correctly refuses on any non-OK result and
discards the entire batch, including previously accepted rows.

A candidate remedy is positive power-of-two scaling of the *entire* row,
including its side, before delivery. Such scaling can preserve each
represented coefficient exactly if there is no overflow, underflow or
round-trip loss. Admission must check strict matrix threshold margins,
finite/backend-finite row sides, full matrix/side equality after delivery,
and unchanged transactional refusal otherwise. Scaling feasibility requires
an integer `k` satisfying both `min_abs * 2^k > small_matrix_value` and
`max_abs * 2^k < large_matrix_value`; large dynamic ranges can prevent this.
Do not drop tiny terms on unbounded columns without a valid compensation.

The quiet logs do not contain aggregate coefficient vectors. This audit
therefore establishes the refusal distribution and code mechanism, but
does **not** establish that uniform scaling is feasible on any particular
refusal case. That needs an independently retained capture of the original
row and native validation. The existing
[`TestSdRootAggWarning.cpp`](../../../../check/bilevel/TestSdRootAggWarning.cpp)
has a live unsafe-truncation control using `5e-10*u >= 1` with unbounded
`u`; a proposed delivery improvement must preserve that protection while
showing exact safe insertion when scaling succeeds.

## Diagnostic pilot proposal

The audit proposes 34 cases: one lexically selected case from each of the
17 unresolved resource/item/rho cells, union every AUTO refusal, every
packing-only refusal absent in AUTO, and both root-only timeouts. Each
selection reason is explicit in the JSON. This is a post-baseline
diagnostic cohort, not an unbiased population estimate or a launched
campaign. It covers the 4/5-resource vector path, all larger high-resource
coverage gaps, the newly identified delivery failures, solved refusal
controls, and root PADM budget allocation. A smaller mechanism-only first
screen can use the union of refusal cases before launching the full pilot.

The [22-case mechanism pilot](sd-mechanism-pilot22.json) is the 16-case union
of AUTO and DENSITY-ONLY refusals plus one lexically selected unresolved
case in each of the six 4/5-resource item-size cells. This retains solved
refusal regression controls and ordinary vector-path controls. It omits
the root-PADM cases because changing their budget is a separate experiment.
It is a source-bound proposal, not a launched campaign or a full-population
performance claim; the 34-case cohort remains available for broader diagnosis.

The two root-only timeouts remain a separate mechanism: their existing logs
attribute nearly all time to PADM, not to the initial LP relaxation. A
stronger cut changing that trajectory is distinct from an explicit heuristic
budget fix. No claim that scaling, wider caps or longer runtime solves all
810 is supported yet.

Reproduce while timing runs are idle:

```sh
python3 -B research/lp-lp-cuts/scripts/audit_or810_sd_delivery.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --output research/lp-lp-cuts/results/or810_bound_tightening_audit/sd-delivery-audit.json
```
