# DSE FTRAN output-index reuse

Dual steepest-edge weight updates need the transformed DSE vector's values,
not ascending output indices. Ordinary `HFactor::ftranCall()` reconstructs
indices with `HVector::reIndex()` after the upper solve whenever indexed input
leads to an output count above 10% of the vector length. That scans every row
even when the full U solve just produced an exact output index set.

`HBS_DSE_FTRAN_UNORDERED` (standard boolean parser, default on) enables a
DSE-only entry point in plain serial dual simplex. It reuses that set in
factor traversal order. This specializes existing HiGHS factor bookkeeping;
it introduces no new simplex algorithm or factorization method.

## Exactness contract

The ordinary FTRAN entry and task/multi dual strategies keep their original
output-index behavior. The DSE entry only avoids a scan for known-index input,
FT updates, the regular full-U solve and an output count above 10%. The full
U loop finalizes each active pivot row once and records exactly those entries
whose pre-division magnitude exceeds `kHighsTiny`. Its values and arithmetic
order are unchanged. An exact zero after division makes that raw list differ
from the reconstructed set, so it triggers the original `reIndex()` fallback.
Tiny nonzero results after division remain present, as in the original scan.
Hyper-sparse U solves, non-FT updates, unknown-index input, low-count outputs
and unsafe fast/finite-math configurations retain ordinary behavior.

This preserves the output count and unique index membership. Ordinary FTRAN
still reconstructs indices when it did before. DSE weights read the array;
density estimates and analysis read the exact count; later vector clearing
uses membership or a full clear, with no dependence on order. Original packed
BTRAN indices/values remain in their original order for factor updates.
Synthetic ticks are unchanged. Numerical recovery and scaled/unscaled solve
decisions are unchanged. There is no new persistent vector storage.

A private compile-time U helper removes DSE-only checks from the ordinary
specialization. `HighsSimplexStats::num_dse_ftran_index_reuses` records actual
avoided full-array scans, resets with the existing per-solve stats, and lets
integration tests prove that the gate selected useful work. It adds no clocks,
shadow solve, matrix copy, global summary or diagnostic environment option.
On the local 64-bit ABI, the counter occupies existing padding with 32-bit
`HighsInt`; it is appended with 64-bit `HighsInt`. Compile-time layout checks
verified that existing field offsets are preserved in both configurations.

The feature branch starts from `bilevel` and does not depend on PRs #18--20.
Replay measurements apply the same kernel to the PR #20 stack, which provides
the capture/replay tooling. V10 captures do not record this new gate, so the
control runner explicitly clears or sets `HBS_DSE_FTRAN_UNORDERED` for every
replay process. This does not change the V10 trace schema or its gate checks.

## Scoped measurement before implementation

A temporary instrument on PR #20 head `e394cf995f` produced immutable source
pin `d2dc0a6e42`. Executables and private libraries were copied, hash-checked,
and their actual library resolution verified. Four accepted V10 captures were
replayed serially against the prior `0afdea849e` kernel pin, without another
task build or solve. All eight replays exited successfully with zero strict
status/optimal-objective mismatches and matching per-trace outcome digests.
The instrument measured DSE calls only and did not alter FTRAN arithmetic.

| Trace | DSE calls | Eligible FT/full-U scans | Eligible scan time / DSE FTRAN time | Share |
| --- | ---: | ---: | ---: | ---: |
| xuLarge1000-1 | 1,877 | 1,856 | 0.00516 / 0.04577 s | 11.3% |
| OR30x250-0.25_6 | 7,660 | 7,325 | 0.00754 / 0.06698 s | 11.3% |
| enigma-0.5 | 1,875 | 1,855 | 0.000220 / 0.001941 s | 11.3% |
| drayage-25-23 | 103,421 | 98,102 | 1.5546 / 6.6949 s | 23.2% |

The observed pre/post-reconstruction counts never differed. The implementation
still checks zero after division instead of assuming it cannot happen. These
are scoped wall-time observations on a loaded local arm64 Mac, not predicted
whole-solver speedups. Clock overhead matters for tiny vectors. This analysis
identified a candidate; only uninstrumented matched controls can establish its
net benefit. The temporary instrument is not part of the production change.
Raw logs and manifests are in the evaluation task's
`scratchpad/dse-ftran-20261016` directory.

## Validation

Primitive tests compare candidate and ordinary FTRAN on the same factor state:
array bits, count, unique index membership, packed snapshots and synthetic
ticks. They exercise density thresholds, vector clearing/reuse, cancellation,
tiny values, fallback paths, FT updates and reinversion. Solver tests exercise
nonuniform scaling, serial DSE and known objectives under bound pins/releases.
Registered ON/OFF processes must prove nonzero reuse when enabled in plain
dual simplex and zero when disabled or when task/multi strategies are forced.
The task graphs are exercised with one scheduler thread. The generic oracle
asserts on all declared non-FT update modes (PF, MPF, APF), so those modes have
only the direct source guard, not an executable fallback fixture.
Final build, ordinary LP/MIP and bilevel suite results, plus
uninstrumented replay/native controls, are recorded after execution.
