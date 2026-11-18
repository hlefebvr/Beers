# Native node-LP reconstruction

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

This extends the ordered cutoff pricing work. It does not change the LP
backend or remove primal feasibility work. The targets are repeated column
pricing at an objective-bound return and a row-matrix construction needed
only for maxima during infeasibility verification.

## Native attribution

A local single-threaded xuLarge1000 source capture from immutable source
`bbe3cc1992` adds observational reconstruction timers to the PR #14–#16
stack. It has 80 warm calls and 354 iterations, including 35 zero-pivot
calls and 16 objective-bound returns. The whole solver reports Optimal,
primal bound `-127.771272802`, dual bound `-127.776494608`, and 72 nodes.
Replaying the capture has zero strict status/objective mismatches; portable
replay still has iteration deviations and is kept separate from native time.

| Native warm calls | Inclusive time |
| --- | ---: |
| LP solve | 0.447205 s |
| `computeDual` | 0.240259 s |
| Column PRICE inside `computeDual` | 0.235405 s |
| BTRAN inside `computeDual` | 0.002604 s |
| Perturbed dual entry | 0.085514 s |
| Cleanup dual reconstruction | 0.046882 s |
| Return dual reconstruction | 0.026931 s |

The last three call-site buckets explain 0.159327 seconds of the 0.167119
seconds outside the older top-level phase timers (95.3%). Rebuild dual work
is already inside the rebuild phase and must not be subtracted again.
Column pricing is about 98% of `computeDual` time. [Row-wise dual PRICE](node_lp_dual_row_price.md)
now computes that PRICE through ordered rows when pi is sparse. The cutoff-return case
alone represents about 6% of warm solve time on this capture; optimizing it
does not eliminate the other reconstruction work.

Restored-basis calls are distinct: 30 calls and 1,534 iterations take
0.788562 seconds, including 0.237081 seconds of row partition construction
and 0.197888 seconds of reconstruction pricing. All 267 native exact checks
miss; there is no return-dual work to reuse. Replay restoration behavior must
not be substituted for this native workload.

These are inclusive, overlapping phase timers from one local diagnostic run,
not stable aggregate performance estimates. Raw source/replay logs, version-5
trace, immutable pin manifest and native-record analysis are retained under
`scratchpad/node-lp-pilot-20261014/reconstruction-profile/` in the evaluation
repository. Builds and measurements are local; motherbase is untouched.

## Reuse contract

Reuse is unconditional since 2026-10-20 (the `HBS_EKK_CUTOFF_PRICE_REUSE=0`
A/B switch was removed). The cache belongs to one
`HEkkDual` solve and can be offered only at its immediate objective-bound
return. It retains complete original-column products after a confirmed exact
cutoff, including the deferred fixed-zero completion. It refuses shifted or
nonfinite costs/products and incompatible state.

The normal return reconstruction still creates its RHS and runs its normal
BTRAN, including density-history and analysis updates. Reuse requires the
same basis, effective costs, matrix/scaling state and a bitwise-identical new
multiplier array, including signed zeros. Any refusal runs the original
column pricing. A hit skips only that pricing call and feeds the retained
products into the existing structural/logical reduced-cost calculations,
basic-variable zeroing, infeasibility invalidation and fresh-dual snapshots.
No approximate result or new cutoff decision is introduced.

Version-6 trace/replay counters report attempts, hits, state refusals and
multiplier refusals. Original pricing time remains visible in
`compute_dual_price_s`. The removed gate's header slot is reported and
ignored on replay.

## Validation and measurements

All 116 selected CTests pass, including ordinary HiGHS and bilevel cases.
Focused LP checks pass 455 assertions in 23 cases with reuse on and 453 in
23 cases in a separate disabled process. The trace tests pass 205 assertions
in six cases, including deliberate raw-gate mismatches that require the
appropriate independent replay override. Tests cover an actual reuse hit,
fixed-zero/nonzero columns, pinned rows and releases, warm resumption, and
refusals for changed multipliers (including signed zero), costs, basis,
matrix identity, scaling space, shifts and nonfinite data.

Immutable candidate source `6035e7097b` and profiling baseline `bbe3cc1992`
include private libraries and SHA256 manifests with verified load paths. Both
binaries embed the older configure-time stamp `66ff3df6dd`; the manifests name
the actual built commits. Six full solver controls match reported status,
primal/dual bounds and nodes. Their replay outcome/deviation signatures also
match, including existing source/replay mismatches (0, 10, 0, 1, 1, 0); these
imperfect traces are functional checks, not throughput evidence.

Four alternating native same-build OFF/ON pairs on xuLarge1000 have identical
per-call status, objective bits and iteration counts. Each capture has 80
warm calls, 354 iterations and 16 eligible returns. ON has 16 attempts and
16 hits, with no refusals; OFF has no attempts. Each capture replays without
strict mismatches. A separate T1-6-2 `mip-lp` pair matches Optimal, reported
bounds `-134.666666667` and 112 nodes.

| Native warm median, four OFF/ON pairs | OFF | ON |
| --- | ---: | ---: |
| LP solve | 0.465458 s | 0.463118 s |
| Reconstruction column pricing | 0.218194 s | 0.198331 s |
| Return dual reconstruction | 0.029539 s | 0.000353 s |

The targeted return work falls by about 98.8%, but total warm time is only
0.5% lower. Timing evidence for net throughput remains mixed: eight additional
same-build OFF/ON replay pairs have warm medians 0.498453 versus 0.430194
seconds, while four earlier cross-binary replay pairs against `bbe3cc1992`
have medians 0.433256 versus 0.466245 seconds (the candidate is 7.6% slower).
The absolute timings vary substantially, and the replay improvement exceeds
the measured cutoff-return cost alone. These observations do not establish a
reliable overall speedup. Keep this candidate separate in the owner's later
aggregate evaluation; the independently gated OFF control is essential.

Raw controls are in evaluation scratch directories `reconstruction-comparison/`,
`reconstruction-native-controls/` and `reconstruction-replay-controls/`, with
reproduction drivers beside them. No remote campaign or dashboard result was
published. Matching this fork's builds is not an independent numerical
certificate, nor a comparison with CPLEX or SoPlex.

## Infeasibility-proof row maxima

Restored-basis row partition construction merits a separate change. Basis
installation/backtracking can invalidate the partition although coefficient
incidence is unchanged. The current reconstruction both checks column order
and transposes all coefficients into a new partitioned row matrix. Bounds and
cost changes already retain the row matrix; repeating that optimization is
unnecessary.

The narrower candidate targets proofs entered without a resident row matrix,
such as checks after moving a scaled infeasible LP back to unscaled space.
The proof captures its column-pricing choice before requesting row maxima;
the original maxima accessor then constructs a full row matrix anyway.
Finite-math builds retain that behavior (the `HBS_EKK_INFEAS_ROWMAX=0` switch
was removed on 2026-10-20). A proof-local
row-max vector can replace the construction without a persistent cache or
row-order change. Nonfinite or unsupported matrix data and unsafe arithmetic
builds retain the original path. It is computed lazily, once, from current original columns.
The empty-row sentinel and maxima policy are unchanged. Proof products still
use the original column arithmetic. An already resident row matrix follows
the existing path, and a later recovery solve constructs its matrix normally.

Version-7 counters and timings distinguish proof-triggered row-matrix builds
from direct column scans. Four alternating native OFF/ON pairs from immutable
source `08823c897e` confirm the attribution: each OFF capture constructs 43
row matrices, including 13 in absent-row-matrix proof preparation; each ON
capture constructs 30 row matrices and replaces those 13 proof constructions
with 13 direct column scans. Both gates for cutoff pricing remain unchanged
and ON in these controls. There are 30 restored calls and 1,534 iterations
per capture, with 17 Optimal and 13 Infeasible outcomes. Every pair has the
same per-call status, objective bits and iteration count. Each capture also
replays with zero strict mismatches.

| Native restored median, four row-max OFF/ON pairs | OFF | ON |
| --- | ---: | ---: |
| LP solve | 1.105700 s | 0.921818 s |
| Proof validation | 0.241782 s | 0.121527 s |
| Absent-row-matrix proof max preparation | 0.139116 s | 0.016354 s |
| All row partition construction | 0.376837 s | 0.220108 s |

This is 16.6% less restored-call time (1.20x) and 88.2% less proof row-max
preparation on this local dense workload. The timers overlap, and absolute
timings vary between runs. These four pairs support the targeted local gain,
not an aggregate or full-solver speedup.

The new source passes all 116 selected CTests. Focused checks pass 527
assertions in 25 cases with row-max reuse ON and OFF, and 525 with both new
shortcuts OFF; trace tests pass 239 assertions in six cases. An actual scaled
infeasible LP returns a dual ray whose row combination exceeds its box upper
bound, then becomes feasible after a bound release. Direct proof tests cover
resident/absent row storage, empty rows, empty proofs, inclusive tiny
filtering, negative coefficients and failed-proof recovery. A separate
T1-6-2 `mip-lp` OFF/ON control matches Optimal, reported bounds
`-134.666666667` and 112 nodes. Raw native controls and reproduction driver
are under `proof-rowmax-native-controls/` and `validate_rowmax.py` in the
evaluation scratch directory. The immutable pin retains the configure-time
`66ff3df6dd` stamp; its manifest records source `08823c897e` and library hashes.
Six additional full solver controls against the cutoff-reuse source
`6035e7097b` match reported status, primal/dual bounds and node count. The six
historical replay outcome/iteration-deviation signatures also match, retaining
their existing mismatches. Raw controls are in `proof-rowmax-comparison/`.
Single full-solver timing pairs are not evidence of an end-to-end gain.

A broader basis-only row-storage cache remains a separate decision. It must
separate coefficient/scaling validity from partition validity and reproduce
the existing prefix/suffix order: arbitrary row storage is permuted by pivots.
There is no existing bulk repartition operation. Account for extra immutable
row storage and retain full reconstruction after matrix/scaling changes.
