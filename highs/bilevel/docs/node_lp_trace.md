# Serial node-LP workload capture and replay

This diagnostic is the first measurement step in the
[node LP performance plan](node_lp_performance_plan.md). It changes no pivot,
pricing, cutoff or recovery policy. It is off unless `HBS_NODE_LP_TRACE` names
an output file. Capture requires `-j 1` and a serial tree; a parallel request
prints a refusal and creates no trace. The destination's parent directory must
exist, and an existing file is refused rather than overwritten.

```sh
HBS_NODE_LP_TRACE=/tmp/bmilplib.nodes.trace \
  build/bin/highs-bilevel \
  -i check/bilevel/instances/benchmark-mixed-integer/bmilplib_110_10 \
  -t 60 -j 1 -r lp-lp
build/bin/highs-node-lp-replay /tmp/bmilplib.nodes.trace
```

Capture scans and copies the model and writes full option snapshots. It is
intentionally expensive and can change wall-clock-driven heuristic budgets or
which work finishes before a time limit. Do not use capture wall time as a
performance result or assume a time-limited captured run follows the uncaptured
tree. The disabled relaxation path performs no model scan, allocation, clock
read or environment read per solve. Simplex phase instrumentation has a null
thread-local sink when capture/replay is inactive.

## Scope and stream

The stream belongs to the main resident MIP LP relaxation. LP copies used by
heuristics or parallel probes do not inherit it. A call-scoped marker around
`HighsSearch::evaluateNode`'s actual main LP call identifies tree records;
`resolveLp` alone does not identify one. Root evaluation is excluded from tree
records through `root_eval_active_`, which remains reliable during the first
plunge, when the global node counter can still be zero.

Intervening solves of that resident relaxation are retained as
`resident_auxiliary` records. These can include root, separation, and probing
work, and are explicitly excluded from the tree timing groups. Separate
heuristic/probe LP objects and a root race's temporary LP objects are excluded.
Their ensuing resident basis install is recorded before the next captured
solve. If no resident solve follows, those excluded solves are absent from the
stream. Each underlying solve is recorded, including repeated solves during
one node evaluation and numerical recovery.

An epoch begins at the first captured solve, a changed matrix/dimension/cost,
or an explicit solver/iterate reset. It carries the exact floating-point model
and the incoming basis, if valid. Row additions/deletions and cost changes use
new epochs in this first version; they are not reconstructed as incremental
structural API calls. External basis installations are recorded by an opt-in
per-`Highs` revision counter, even if the supplied basis has identical statuses.
Restoring an internally stored iterate starts a new epoch because its native
factorization cannot be serialized.

Subsequent records contain changed column/row bounds, including fixed lambda
columns, pinned rows and bound releases on backtracking. Each solve also
records all registered option values as actually used, the fast/full LP entry
point, the frozen-random-vector latch, raw return/model statuses, objective,
iteration count, primal/dual infeasibility summaries, and call-scoped phase timings. The epoch retains original
presolved-tree integrality and complementarity pair metadata separately. The
standalone LP has empty integrality and annotations, so it cannot route back
into MIP search.

## Replay and interpretation

Replay retains one `Highs` object between bounds-only records. It applies
recorded bounds and reinstalls a basis only at epoch anchors or a recorded
external basis installation. It does not install the captured basis at every
node. Basis factorization survives normal bounds-only records through the same
API as the original tree. Parsing, bound updates and basis installation occur
outside the solve timer. The original per-call remaining wall allowance is
converted to the replay object's cumulative clock; these clocks and the
uncaptured search's heuristic budgets cannot be made identical.

The report separates source and replay measurements into:

- `tree_warm`: tree calls without a structural/reset anchor or basis reinstall;
- `tree_restore`: tree calls after a recorded basis reinstall;
- `tree_anchor`: first tree call of a structural/reset epoch;
- `resident_auxiliary`: all recorded non-tree resident calls.

Each epoch reports dimensions, nonzeros and matrix density outside timed regions,
with reason bits 1 = initial, 2 = structural/cost change, 4 = explicit reset.
Each group reports solves, zero-pivot and 1–3-pivot solves, simplex iterations,
solve wall time, HEkk solve time, initialization, dual rebuild, CHUZR,
CHUZC, FTRAN, dual/primal updates, basis/factor updates, and exact objective
cutoff computation. The exact cutoff bucket also counts checks and misses
(the exact value did not justify the perturbed objective's crossing).
It now separates exact BTRAN and pricing time, average transformed-dual-vector
density, eligible/deferred matrix nonzeros, and successful-cutoff completion
work. Work counters count entries visited over all checks; they can exceed
the matrix's own nonzero count.
CHUZC combines
BTRAN, matrix pricing and the ratio test. FTRAN includes the bound-flip and
steepest-edge transforms. The dual-update bucket also includes the immediately
preceding pivot verification; primal update includes edge-weight maintenance.
Rebuild includes reinversion when required. Initialization includes the
initial basis-factor setup, work arrays and initial primal/dual reconstruction.
These nested timers do not sum independently to the total. Work outside the
listed dual-simplex phases, including primal cleanup, remains in the residual
HEkk/solve time. General factor and pivot PRICE internals are not independently
split yet; exact-cutoff BTRAN and PRICE have dedicated nested timers.

`HBS_EKK_CUTOFF_PRICE_SHADOW=1` adds an opt-in diagnostic to an active timing
scope. After the primary BTRAN, it compares the existing row kernel in separate
buffers when the resident partitioned row matrix is valid. It records shadow
pricing time/work, worst product and bound errors, cutoff-decision
disagreements, non-finite cases, and unavailable matrices. It retains the
original eligible column products and the original cutoff decision. It does
report error maxima only for finite comparisons; a zero maximum with a
non-finite count is not evidence of finite agreement. It does
not initialize a row matrix or update pricing-density history for the shadow.
The existing row kernel's summation order and intermediate/final tiny-value
handling differ from column pricing; zero disagreement on one workload does
not establish numerical interchangeability.

Shadow work is additional work inside the solve timer. Its LP wall/HEkk time
must not be compared with an unshadowed solve as a throughput result. Compare
the isolated matrix-product times, errors and workload counts; then disable
the shadow for performance controls. For example:

```sh
HBS_EKK_CUTOFF_PRICE_SHADOW=1 build/bin/highs-node-lp-replay /tmp/bmilplib.nodes.trace
```

`captured_*` measurements time the actual solve call and phases, excluding
capture serialization. Replay prints every iteration deviation and its total,
so a different pivot path is visible. Epoch factorization costs must not be
pooled into bounds-only node throughput. Direct API work and full search costs
are outside the replay solve timer and need separate end-to-end measurement.

Raw return and model statuses must agree. An `Optimal` objective must agree
within `1e-7 * max(1, abs(captured objective))`. Cutoff, infeasible, unbounded,
iteration/time-limit and numerical outcomes are checked as statuses; their
reported objectives are retained for diagnosis but are not treated as optima.
The executable exits nonzero on a mismatch or malformed/incomplete stream.
A numerical/limit status disagreement is evidence to inspect, not permission
to silently reclassify it as equivalent.

## Limits of the first version

Native basis factors, basis ordering, running density estimates, perturbation
state and random-generator state are not serialized. Stored DSE weights are
retained, but their generation guards may refuse them after an epoch is
reconstructed. Replay therefore reproduces the LP workload and warm updates;
it does not promise identical pivots. Compare source/replay phase and iteration
deviations before treating replay timing as the source's throughput.

The binary format has a magic/version guard, native endianness and IEEE-double
sentinel, `HighsInt` width, capture HiGHS version/git hash, and an exact option
schema. It is a short-lived research format, not an archival interchange
format. Version 2 added the exact-cutoff timing and counters; version 3 adds
exact-product and shadow metrics. The reader accepts versions 1 and 2 too;
their missing captured fields are reported as zero because they were not
measured. Use a compatible build. Replay refuses different values of the LP
behavior gates `HBS_EKK_DUAL_REUSE`, `HBS_EKK_OBJBOUND_FIRSTCHECK`,
`HBS_DSE_CARRY`, and `HBS_NO_FROZEN_RANDVEC`; capture and replay should use the
same environment for these. The diagnostic shadow environment is recorded
and reported separately in version 3. It can differ at replay because the
original products/decisions remain authoritative, but its timing overhead can
affect a tight time limit. Callback behavior is not serialized.

Tests exercise the live capture gate against an uncaptured control, actual tree
records, serial replay, parallel refusal, resident factor retention, row pins,
fixed-column releases, infeasibility, identical-basis installation, explicit
solver resets, structural epochs, corrupted expectations and incomplete files.

A local check on `general20-20-10-20-20-4` illustrates the limitation: the
uncaptured and captured solves agreed on their final objective and node count,
but strict replay found raw status and intermediate optimal-objective
mismatches after native state reconstruction. That trace cannot support a
claim about source node throughput. The integration fixture
`bmilplib_110_10` exercises real tree calls, row pins and releases with zero
status/objective mismatches, while still showing iteration deviations. Both
outcomes are reported explicitly; the checks are not weakened for the harder
trace.
