# Private preparation, rank-only delivery: complete seven-case screen

Neither delivery profile establishes a useful runtime improvement. Static
rank-only delivery solves7/7 against7/7 control but is4.1% slower in the
shift1 aggregate. Passive delivery solves6/7 and loses OR15 `_7`; its nearly
flat common-solved ratio excludes that loss. Keep both experimental and keep
the automatic release selector disabled.

## Frozen experiment and independent audit

All21 planned logs are complete: control, private-static and private-passive,
seven structurally eligible LP-LP models, seed0,300s including preparation,
three concurrent single-threaded jobs and configurations run sequentially.
The fixed cohort contains all five eligible OR15 models plus `pb6.dat-50`
and `sento1.dat-50`; no case was excluded after observing outcomes.

The executable and actual private shared library come from frozen
`f2100cf7460b7f555f72ced44c1434eac1ed898e`, pin
`/home/tkleinert/bench-pins/lp-private-rank-f2100cf74`. Independent audit
recomputed all eight manifest hashes and14 input-file hashes, checked the
wrapper/private-library resolution evidence, and parsed all21 raw logs.
All parameters and raw environment headers exactly match the predefined
plan. All18 actual-configuration preflights pass. Archived generic integrity
checks report zero status/reference/all-pair correctness flags; this separate
audit also checks all cross-run primal/proven-dual comparisons at the declared
relative tolerance. These checks support consistency, not a new independent
mathematical proof of the cuts.

`HBS_RADIAL_POLICY_BOUND` and `HBS_PLUNGE` are absent in every actual arm.
No standalone radial, ordinary conic or menu-preparation delivery tag appears;
the private counters identify all worker rows separately. Slack/common-resource
rank are enabled only in the private arms; floor-cap tightening is OFF in
this experiment. The worker radial floor guides its own19-row ordinary base
and final rank search. The new main payload is exactly one rank row or zero.
The branch policy and ordinary search cadence remain unchanged.

The full campaign was finalized with live history preserved:439 labels and
396 distinct result directories, according to its finalization artifact.
This audit performs no new solver run, build, publication or database edit.

## Every measured case

Times use the final main solver Timing report. TL denotes the300s limit.
Preparation is included; no worker cost was subtracted.

| Instance | Control s | Static s | Passive s | Rank found in both private arms | Static change | Passive change |
|---|---:|---:|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 |142.21|142.50|142.89|0|+0.20%|+0.48%|
| OR30x100-0.50_5.dat-50 |140.50|140.82|141.01|0|+0.23%|+0.36%|
| OR30x100-0.50_6.dat-50 |160.63|160.37|159.57|0|−0.16%|−0.66%|
| OR30x100-0.50_7.dat-50 |299.18|289.88|300.00 TL|1|−3.11%|lost solve|
| OR30x100-0.50_9.dat-50 |195.06|204.20|194.34|1|+4.69%|−0.37%|
| pb6.dat-50 |25.60|25.85|25.84|0|+0.98%|+0.94%|
| sento1.dat-50 |78.10|100.97|78.14|1|+29.28%|+0.05%|

| Comparison to control | Solves | Common solved | Faster / slower on common | Shift1 ratio | Shift10 ratio |
|---|---:|---:|---:|---:|---:|
| Private static |7 vs7|7|2 /5|1.041160|1.039828|
| Private passive |6 vs7|6|2 /4|1.001274|1.000960|

No solve is gained. The passive lost case is `_7`: control proves its requested
0.01% tolerance at299.18s; passive ends at300s with0.0105% gap. Its primal is
27127.102853 and dual27124.2525943, versus control dual27124.3923506. The
small distance from the tolerance boundary makes repeat sensitivity plausible;
it does not erase the recorded loss. Capping all seven times at300s gives
passive/control ratios1.001483 and1.001222 at shifts1 and10, with the lost
solve still reported separately.

The one static case with both an actual rank payload and a shorter runtime
is `_7`, about3.1% in this seed. That is insufficient evidence of a repeatable
subset benefit: static `_9` and `sento1` regress, and passive `_7` loses the
solve. All four no-rank cases have exactly the same main node count as control
in both private arms. Their small positive/negative timing changes therefore
provide no cut-effect evidence.

## Worker versus main delivery

Each private case independently certifies a radial floor with16 branch LPs
(15 resources plus availability) and adds one worker-only radial row. Static
and passive preparations have identical profit floors, selector/probe counts,
direct iteration counts and rank/no-rank decisions for every case. The reported
combined private preparation ranges0.0316–0.0943s for static and0.0316–0.0930s
for passive. Every raw log contains the separate Preparation phase, consistent
with the private duration at the report's two-decimal precision and included
in total time. The shared five-second limit never binds in these14 cases.

| Instance | Worker base rows | Worker rank | Static main rows | Passive registered | Passive mapped / refused | First positive-depth selection |
|---|---:|---:|---:|---:|---:|---|
| OR15 `_10` |19|0|0|0|—|—|
| OR15 `_5` |19|0|0|0|—|—|
| OR15 `_6` |19|0|0|0|—|—|
| OR15 `_7` |19|1|1|1|1 /0|depth16, one row|
| OR15 `_9` |19|1|1|1|1 /0|none logged|
| `pb6.dat-50` |13|0|0|0|—|—|
| `sento1.dat-50` |19|1|1|1|1 /0|depth17, one row|

Thus positive full private generation is observed on exactly three cases,
including an imkp model; it does not identify a uniformly favorable subset.
All three passive payloads map and seed successfully after ordinary root
processing, with zero mapping refusals, zero main rows at pooling and zero
extra pooling LP solves. Two have a logged actual positive-depth selection.
For `_9`, there is no such logged event and its node count equals control.
The event is deliberately only the first positive-depth selection; its rows
field is not a total insertion counter, and absence of that event is not a
measurement of every possible root-level pool interaction.

Static `_9` increases nodes322138→347176; static `sento1` increases
137919→169338. Static `_7` decreases530676→526841. Passive `_7` processes
544858 nodes before its timeout; passive `sento1` processes137740. These
trajectory changes are diagnostics, not substitutes for the end-to-end results.

The generic campaign table's ordinary Conic/Menu-prepared columns are zero
because private preparation intentionally suppresses those worker tags. Use
the dedicated [conic-private-rank] counters and the independent TSV; do not
interpret those generic zeros as absence of the private payload.

## Reproduction and limits

Run the standard-library raw audit, with no optimization calls:

```bash
python3 research/lp-lp-cuts/scripts/audit_private_rank_campaign.py
```

It writes
`results/high7_private_rank/independent-private-audit.json` and
`independent-private-cases.tsv`, retaining per-log hashes, worker/main/menu
counters, original paths, parameters, current pin/input verification and
independently recomputed common/capped ratios. The plan, preflight summaries,
pin evidence, generic analysis and full timing table are retained alongside.
Raw logs remain in the authorized evaluation result directories.

This is one seven-model seed0 screen. No paired-seed repeat, statistical
significance, broad class speedup or publication novelty is established. The
experiment demonstrates correct isolation and actual rank-only delivery,
while its measured runtime result remains negative or inconclusive.
