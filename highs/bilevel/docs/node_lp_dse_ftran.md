# DSE FTRAN output-index reuse

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

Dual steepest-edge weight updates need the transformed DSE vector's values,
not ascending output indices. Ordinary `HFactor::ftranCall()` reconstructs
indices with `HVector::reIndex()` after the upper solve whenever indexed input
leads to an output count above 10% of the vector length. That scans every row
even when the full U solve just produced an exact output index set.

A DSE-only entry point in plain serial dual simplex (unconditional since
2026-10-20; the `HBS_DSE_FTRAN_UNORDERED=0` A/B switch was removed). It reuses that set in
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
the capture/replay tooling. V10 captures do not record this gate, so the
control runner explicitly cleared or set `HBS_DSE_FTRAN_UNORDERED` (removed on
2026-10-20) for every replay process. This did not change the V10 trace
schema.

## Scoped measurement before implementation

A temporary instrument on PR #20 head `e394cf995f` produced immutable source
pin `d2dc0a6e42`. Executables and private libraries were copied, hash-checked,
and their actual library resolution verified. Four accepted V10 captures were
replayed serially against the prior `0afdea849e` kernel pin, without another
build or solve from this task. All eight replays exited successfully with zero strict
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
identified a candidate; only controlled uninstrumented comparisons can establish its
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

Release builds of the independent branch and the PR #20 control stack passed.
The final code was validated as follows (2026-10-16):

| Configuration | Selected bilevel/C API CTests | Ordinary HiGHS tests, each with gate ON and OFF |
| --- | ---: | ---: |
| Independent branch, pin `b4f6d912fb` | 115/115 | 337 cases / 1,305,844 assertions per gate |
| Same kernel on PR #20, pin `debbceb1a4` | 125/125 | 359 cases / 1,817,816 assertions per gate |

The separate ON/OFF DSE test processes passed in both configurations.
[Linux CI](https://github.com/thkleinert/highs-bilevel/actions/runs/38871269501)
also passed all 282 registered tests on the independent branch.

Native controls used immutable executable/private-library pins, one task-owned
solver process at a time, one solver thread, 120 s and 300 nodes. Other work
was active on this shared Mac. The PR #20 stack
compared parent `0afdea849e`, candidate and same-candidate gate OFF (30 runs).
The independent branch compared its own gate ON/OFF (20 runs). Each ten-case
set had six reported-optimal objective agreements and four incomplete cases
with **no objective verdict**. The six completed objectives also agreed
across branches. Each set had nine identical reported trajectories; drayage's
heuristic iterations varied, while its incumbent, bound, nodes and synthetic
ticks matched. Exit/status pairs, feasible-incumbent status and all reported
bound/integrality/row/complementarity violations were audited. These were
correctness controls, not native throughput measurements.

The final PR #20-stack pin also completed twelve strict V10 replays: four
traces (xuLarge, OR, enigma, drayage), each under parent, candidate ON and
candidate OFF. All exited successfully, had zero strict status/optimal-objective
mismatches and matched per-trace outcome digests. Input trace hashes were
recorded and rechecked after the run. Those single-pass controls establish
correctness agreement on the captured streams, not a timing result.

## Exploratory performance controls

Before the stats-counter layout refinement, uninstrumented candidate
`fbe42ac5a7` was compared to the PR #20 kernel `0afdea849e` in two rounds.
The first used five alternating pairs on xuLarge/OR/enigma and three on
drayage (36 replays). The follow-up rotated parent/candidate-ON/candidate-OFF:
seven repetitions on xuLarge, three on OR and two on drayage (36 replays).
All 72 replays exited successfully with zero strict status/optimal-objective
mismatches and identical per-trace outcome digests across arms.

The table gives ratios of median solve CPU seconds; below one means faster.
Each cell lists warm / restored tree-node solves. These are descriptive
measurements on a shared arm64 Mac, **not established speedups**.

| Trace | Initial candidate/parent | Follow-up candidate/parent | Follow-up same-pin ON/OFF |
| --- | ---: | ---: | ---: |
| xuLarge1000-1 | 1.109 / 1.121 | 0.982 / 1.017 | 0.970 / 1.050 |
| OR30x250-0.25_6 | 0.995 / 1.137 | 1.078 / 1.038 | 1.048 / 0.905 |
| enigma-0.5 | 1.011 / 0.932 | -- | -- |
| drayage-25-23 | 0.950 / 0.901 | 0.948 / 0.941 | 0.891 / 0.892 |

Drayage's restored-node FTRAN timer ratios were 0.823 and 0.812 against the
parent, and 0.794 for the follow-up same-pin ON/OFF comparison. This is a
promising factor-heavy target. The smaller/dense traces do not establish a
stable benefit: their distributions overlap widely and unchanged bookkeeping
timers also move. Recorded one-minute host load ranged from 14.4--27.3 in
the first round and 13.8--142.7 in the follow-up. The later host had concurrent
unrelated builds, so the final layout-preserving pins receive correctness
controls only. Do not attribute the prototype ratios to those final pins.

No aggregate benchmark, current-baseline comparison, x86 result or CPLEX/SoPlex
comparison has been performed for this change. Motherbase was untouched.
The default-on gate exposes the candidate for the owner's later aggregate
benchmark; merge/performance acceptance still needs that controlled evidence.
Raw logs, manifests, scripts and outcome audits remain under the evaluation
task's `scratchpad/dse-ftran-20261016` directory.
