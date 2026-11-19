# Ordered row pricing for dual-simplex cutoff checks

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

The exact objective-cutoff check often multiplies a dense LP matrix by a very
sparse BTRAN vector. Column pricing still reads every eligible coefficient.
The candidate uses the resident partitioned row matrix to visit only rows
whose actual multiplier is nonzero. This specializes one operation inside
HiGHS; factorization, pivoting, infeasibility recovery and primal maintenance
retain their existing implementation.

## Eligibility and arithmetic

Eligibility is cached when the resident row matrix is rebuilt. Every original
column must contain finite coefficients and strictly ascending unique row
indices. The row partition must remain valid and in the current scaling
space. Every multiplier must be finite. Unsafe fast-math builds retain column
pricing. The row work estimate includes nonbasic coefficient visits and the row scans
and result packing. It must be at most half the eligible column coefficient
work; otherwise the original path remains selected.

The dedicated kernel visits rows in ascending order, accumulates only selected
nonbasic columns, performs no intermediate tiny-value clipping, and applies
the column kernel's strict final `fabs(product) > kHighsTiny` test. This
preserves each column's contribution order. It does not use the general row
pricing kernels, which have different clipping and accumulation rules.
Partition swaps do not change the contribution order. Bounds and costs can
preserve eligibility; structural/coefficient/scaling and basis restoration
invalidations cause the resident row matrix and eligibility to be rebuilt.

Contribution order alone is not a portable bitwise arithmetic guarantee:
compilers can contract multiplication and addition differently between a
scalar reduction and a row scatter. Every predicted successful cutoff and
nonfinite estimate therefore runs the original column oracle before the
existing bound calculation and publication. No new pruning decision uses
unconfirmed row products. Fixed nonzero columns remain in the bound; fixed
zero columns are completed by column pricing only after a confirmed cutoff.
Pinned row contributions remain. A finite row-estimate miss can delay cutoff
if arithmetic differs; shadow and trajectory controls expose this possibility.

The candidate is unconditional since 2026-10-20 (the `HBS_EKK_CUTOFF_ROW_PRICE=0`
A/B switch was removed); compare against a pre-change binary for controls. (The development shadow
`HBS_EKK_CUTOFF_PRICE_SHADOW`, which compared every selected row check against
the oracle, was removed on 2026-10-20; the unit cases keep that comparison.)

## Local evidence (2026-10-15)

The local Mac comparison uses immutable executable/private-library pins from
source `9d851f72bd` (eligible column pricing plus observational diagnostics) and
`49290a3568` (this candidate), with SHA256 manifests and verified library loads.
The embedded Git stamp is the older CMake configure-time `b37dc3b5e4`; the
manifests record the actual built source commits explicitly. No aggregate
campaign was run against the evaluation database's current baseline.

Four alternating baseline/candidate replay pairs on the same dense
xuLarge1000 trace give:

| Warm tree LP calls, 80 per replay | Baseline median | Candidate median |
| --- | ---: | ---: |
| Solve time | 0.821297 s | 0.341772 s |
| Exact-cutoff computation | 0.520942 s | 0.048605 s |

This is a 2.40x warm-LP speedup (58.4% less solve time) and 90.7% less exact
cutoff time on this workload. Every pair has the same 355 warm iterations,
393 exact checks and 377 misses, with zero strict status/objective mismatches.
The candidate selects row pricing on all 393 checks and confirms 18 using
column pricing (16 cutoffs and two nonfinite estimates). Row pricing visits
13,917,273 entries versus 429,458,096 potential eligible column entries.
The average actual BTRAN density is 2.02%. Extra diagnostic shadow work is
excluded from these timing controls.

A separate pair of native source captures corroborates the result without
reconstructing factors: 80 warm calls take 0.718383 versus 0.332831 seconds
(2.16x). Both have 354 iterations, 300 exact checks and 284 misses; exact
cutoff time falls from 0.404168 to 0.041255 seconds. Restored-basis calls are
kept separate: 30 calls and 1,534 iterations take 0.920009 versus 0.575240
seconds. These source timings exclude trace serialization. One source pair
is corroboration, not a stable aggregate estimate.

Across the six diagnostic traces, 1,451 selected row checks have zero bitwise
eligible-product disagreements, zero finite bound error and zero cutoff
decision disagreements in shadow mode. There are 73 nonfinite comparisons,
including legitimate minus-infinity bounds; zero finite error does not
certify those cases. The direct general row kernel examined earlier had
small nonzero product differences and is not this production kernel.

All six full solver controls match exactly on reported status, primal and
dual bounds, and node count: interdiction55-10 (1), general20 (300, solution
limit), rndgraph25 (5), bmilplib410 (5), xuLarge600 (15), and xuLarge1000 (72).
A separate T1-6-2 `mip-lp` control matches Optimal status, reported bounds
`-134.666666667`, and 112 nodes. These controls use two builds of this fork and do not provide
independent numerical certificates. Single full-solver timing pairs do not
establish an end-to-end speedup.

The six replay outcome and iteration-deviation signatures are unchanged.
Existing strict source/replay mismatches remain 0, 10, 0, 1, 1, 0 respectively;
those imperfect traces are functional controls and do not support throughput
claims. Both new xuLarge1000 source captures replay with zero mismatches.

Validation passed all 116 selected CTests, including ordinary HiGHS tests,
plus 495 assertions in 24 focused/shadow cases and 385 assertions in 22
separate-process disabled controls. Tests cover FMA/cancellation/tiny rules,
real partition swaps, dense sentinels, unsorted/duplicate/nonfinite fallback,
scaling and structural invalidation, pins/releases, and deliberately wrong
row estimates rejected by the column oracle.

Raw data and reproduction scripts are retained in the evaluation repository
under `scratchpad/node-lp-pilot-20261014/`: `ordered-cutoff-analysis/`,
`ordered-cutoff-comparison/`, `ordered-source-controls/`, and pin manifests.
All builds, captures, replays and solves were local. Motherbase received no
competing load. General performance, other compiler lanes, and comparison
with CPLEX/SoPlex remain separate evaluation questions.
