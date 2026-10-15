# Native node-LP reconstruction and cutoff-return pricing

This extends the ordered cutoff pricing work. It does not change the LP
backend or remove primal feasibility work. The target is repeated column
pricing when returning immediately after an objective-bound cutoff.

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
Column pricing is about 98% of `computeDual` time. The cutoff-return case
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

`HBS_EKK_CUTOFF_PRICE_REUSE=0` disables reuse; the default is on. Use separate
processes for controls because the gate is cached. The cache belongs to one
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
`compute_dual_price_s`. The reuse gate is recorded and a deliberate replay
control requires `--allow-cutoff-price-reuse-change`.

## Validation and measurements

Implementation controls and measurements are in progress.
