# Serial node-LP workload capture and replay

This diagnostic is the first measurement step in the
[node LP performance plan](node_lp_performance_plan.md). It changes no pivot,
pricing, cutoff or recovery policy. It is off unless `HBS_NODE_LP_TRACE` names
an output file. Capture requires a serial tree (`threads=1`, `parallel` off,
which `HBS_DETERMINISTIC=1`, the default, also gives a `-j 2` request); a
parallel request prints a refusal and creates no trace. Capture is a feature
of the tuned `highs` LP backend: with `--lp-backend highs-upstream` or `cplex`
the request is refused with `[node-lp-trace] disabled: requires the highs LP
backend` and no file is written. On `highs` the relaxation arms
`HighsLpBackend::setNodeLpTrace` for each recorded solve and the backend
records its native `optimizeLp`/`optimizeLpNodeResolve` call with the
request's per-solve options (time limit, objective bound, simplex strategy,
solver) applied, which is what a replay reproduces. The destination's parent directory must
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
scope. When the ordered-row cutoff candidate is selected, it compares its
products against original column pricing for every check, including misses.
The `row_*` fields report selected checks, rejected eligibility/work estimates,
visited entries, production confirmation counts and time, nonfinite estimates,
bitwise product disagreement counts, worst finite product/bound errors and
cutoff-decision disagreements. `row_price_s` is the ordered scatter time;
`row_confirmation_price_s` is the mandatory production oracle pricing time.
The extra oracle used only for shadow comparison belongs to `shadow_price_s`.
`exact_eligible_nnz` is potential column work on selected row checks, not
visited column entries. `row_visited_nnz` counts resident row-prefix visits,
including entries rejected by the fixed-zero selection mask. Production
confirmation time is nested inside `exact_price_s` and must not be added to it.
The original column oracle confirms every predicted successful cutoff before
pruning or publishing duals. Finite row misses can delay cutoff if arithmetic
rounding differs. See [the acceptance contract](node_lp_ordered_pricing.md).

When the row candidate is not selected, the existing row kernel can still be
compared with column pricing in separate buffers; those comparisons use the
`shadow_*` fields. Its summation order and tiny-value handling differ from the
column kernel. Error maxima are recorded only for finite comparisons; zero
error alongside nonfinite counts does not establish finite agreement. The
shadow never initializes a row matrix or updates pricing-density history.

Shadow work is additional work inside the solve timer. Its LP wall/HEkk time
must not be compared with an unshadowed solve as a throughput result. Compare
the isolated matrix-product times, errors and workload counts; then disable
the shadow for performance controls. For example:

```sh
HBS_EKK_CUTOFF_PRICE_SHADOW=1 build/bin/highs-node-lp-replay /tmp/bmilplib.nodes.trace
```

Replay groups also report `solve_cpu_s`, the thread CPU time of the solve
calls; on a loaded machine it is a much steadier comparison than `solve_s`.
Captured groups report zero for it.

Each replay group also prints a `<group>_ekk` line of per-solve fixed work in
HEkk: `computeDual`/`computePrimal` calls and time, fresh-dual reuses, row-wise
matrix builds, factor solve-error checks (and the refactors they triggered),
INVERTs, perturbed dual solves and random-vector regenerations. Since version 8 these counters
are serialized and also reported for captured groups; older captures have zero
for counters they did not record. The summary line
adds `identical_reinstalls` (non-anchor basis reinstalls whose statuses equal
the resident basis) and the frozen random-vector latch: the number of records
captured with the latch off and the first such record, which is also printed as
`randvec_latch record=...`.
`outcome_digest` hashes every record's replay call status, model status,
iteration count and objective bits. Equal digests summarize matching per-call outcomes in
two replays; they do not record intermediate pivots or bases. Use explicit
basis/pivot checks when those are required. A time-limited capture's tail records can
hit the converted wall-clock limit at different points on a loaded machine,
which makes those replays nondeterministic; `--no-time-limit` removes the
per-record time limit for such A/B replays (those records then report their
unlimited outcome as a status mismatch against the capture). With
`HBS_FREEZE_GUARD_TREE` set, replay cannot reproduce the tree-only guard; it
keeps the random vectors frozen for every record, ignores the recorded latch and
prints `randvec_latch_ignored=1`.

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

## Native reconstruction attribution

Version 5 adds call-scoped times for `computeDual` (including nested BTRAN and
column pricing), `computePrimal`, dual solve initialization, cleanup, primal
recovery, return-from-solve, factor construction and row partition construction.
Counts accompany the main reconstruction calls. Call-site buckets distinguish
unperturbed and perturbed dual entry, cleanup, rebuild and return dual work.
They observe the existing operations and do not change numerical decisions.

These times overlap: `compute_dual_price_s` and `compute_dual_btran_s` are inside
`compute_dual_s`; call-site dual buckets are alternative classifications of
that same work, and cleanup/return/factor/row work can also be inside existing
initialization or rebuild scopes. Do not add these buckets to each other or
subtract them all from EKK time. Compare native warm and restored groups
separately from reconstructed replay, and count actual calls before selecting
a cache or reconstruction optimization.

Version 6 records cutoff-return pricing reuse attempts, hits, state refusals
and bitwise multiplier refusals. A hit skips only column pricing after the
normal reconstruction BTRAN. The BTRAN, reduced-cost updates and fresh-dual
snapshot remain in their existing scopes. `compute_dual_price_s` therefore
measures the column pricing that still runs, including fallback work.

Version 7 adds `infeasibility_proof_s`, nested `proof_rowmax_s` and counts of
proof-triggered column-max scans versus full row-matrix constructions. The
proof timer covers the validation overload used by internal and external
checks; the external wrapper's preliminary BTRAN remains outside it. Row-max
preparation may also include an existing `row_partition_s` scope. These are
inclusive timers and must not be summed. The independent
`HBS_EKK_INFEAS_ROWMAX` gate is recorded; deliberate changes require
`--allow-infeas-rowmax-change`.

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
format. Version 2 added exact-cutoff timing; version 3 added exact-product and
shadow metrics; version 4 adds ordered-row measurements and records
`HBS_EKK_CUTOFF_ROW_PRICE`. Version 5 adds native reconstruction attribution;
version 6 adds cutoff-return pricing reuse counters and records
`HBS_EKK_CUTOFF_PRICE_REUSE`. Version 7 adds proof row-max preparation metrics and records
`HBS_EKK_INFEAS_ROWMAX`. The reader accepts versions 1 through 7 too. Missing
captured metrics are zero because they were not measured, and missing behavior
gates are explicitly reported as `unrecorded`; those historical traces may
exercise the new candidate. Replay refuses different values of the four
original LP gates `HBS_EKK_DUAL_REUSE`, `HBS_EKK_OBJBOUND_FIRSTCHECK`,
`HBS_DSE_CARRY`, and `HBS_NO_FROZEN_RANDVEC`. Version 4 also requires the captured
row-pricing gate unless `--allow-cutoff-row-price-change` explicitly requests
an A/B experiment. Version 6 similarly requires the pricing-reuse gate unless
`--allow-cutoff-price-reuse-change` is supplied. Each override applies only to
its named gate. Raw statuses,
objective validation and iteration-deviation reporting remain active.

For a version-4 trace captured with the default row gate, an explicit control
is:

```sh
HBS_EKK_CUTOFF_ROW_PRICE=0 build/bin/highs-node-lp-replay --allow-cutoff-row-price-change /tmp/bmilplib.nodes.trace
```

The diagnostic shadow environment is recorded separately since version 3 and
may differ on replay; its overhead can affect a tight time limit. Callback
behavior is not serialized.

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

The PR #20 follow-up also probed `bmilplib_410_8`. Native ON/OFF/capture
solves agreed, but strict replay found one raw-status mismatch at record 14:
captured `Infeasible`, replayed `ObjectiveBound`. The same trace gives the
same mismatch and digest on the pre-follow-up build (`90250767df`), the
unordered-map and universal-row-id builds, and the final hybrid, with the
position gate both ON and OFF. No position maps were built or used in this
stream. It is not accepted as an additional replay regression fixture or as
source-throughput evidence; the strict mismatch check remains unchanged.

## Integrated persistence diagnostics (version 8)

Version 8 keeps versions 5–7's native reconstruction attribution and adds
`HighsEkkWorkCounters` to each captured record. Native and replay `_ekk` groups
both report solve-error checks/cache hits, primal reuse, canonical row
repartition work and checker results. The four perturbed-dual reuse counters
and three primal-delta counters of the removed gates keep their V8 slots:
captures write zero and replay discards whatever an older capture recorded. These counters and
timers overlap existing reconstruction scopes; do not sum them as exclusive
costs. Older captures have zero for counters they never measured.

The header records the raw values of `HBS_EKK_SOLVE_ERROR_CACHE`,
`HBS_EKK_PRIMAL_REUSE`, `HBS_EKK_AR_REPARTITION` and `HBS_FREEZE_GUARD_TREE`,
plus two reserved slots that held the removed `HBS_EKK_PRIMAL_DELTA` and
`HBS_EKK_DUAL_PERTURBED_REUSE` (captures write `unset`; replay prints
`retired_persistence_environment=<name> captured=<value> ignored=1` and never
refuses them, because no current binary can reproduce them). The layout, and
so the version, is unchanged. Replay refuses
changes of the four live gates unless `--allow-persistence-change` is supplied. This override does
not authorize changes to the independently guarded cutoff or proof-rowmax
gates. Checks of recorded status and optimal objectives remain active with
all overrides and with `--no-time-limit`.

## Dual row PRICE (version 9)

Version 9 appends `computeDual` PRICE counters to each record: PRICE calls,
calls using the ordered row kernel, guard and density refusals, coefficients
visited by the selected kernels and by an equivalent column scan, row-kernel
time (a subset of `compute_dual_price`) and shadow comparisons, bit mismatches
and time. The header records `HBS_EKK_DUAL_ROW_PRICE` and
`HBS_EKK_DUAL_ROW_PRICE_SHADOW`; replay refuses a changed gate unless
`--allow-dual-row-price-change` is supplied, and only reports the shadow
value. Other overrides do not authorize this gate. See
[the PRICE contract](node_lp_dual_row_price.md).

## Row-wise position update (version 10)

Version 10 appends `HEkk::updateMatrix` counters to each record: calls and
inclusive time (`ar_update_s`, nested in `factor_update_s` for dual pivots),
positioned updates and fallback pivots, counting-scan steps and entries, map
builds, refusals and build time. Three retired diagnostic scalar slots stay
reserved/zero to preserve V10's binary layout. The header records
`HBS_EKK_AR_POSITION_UPDATE` and a reserved legacy string; replay refuses a
changed gate unless `--allow-ar-position-change` is supplied. Other overrides
do not authorize this gate.
See [the update contract](node_lp_ar_position_update.md).

Replay reports thread CPU seconds on Windows and platforms exposing
`CLOCK_THREAD_CPUTIME_ID`; unsupported platforms report zero for that metric.
Wall time remains available. `--no-time-limit` removes only the recorded solve
time limit, which can make the tail of a time-limited capture deterministic.

The production position-update shadow was removed after validation. V10
continues to write zero into its three retired diagnostic scalar slots and
`unset` into its retired header slot, and reads/discards these values from
older captures. These compatibility slots add no production copy, comparison,
environment gate or process summary. Position-map regression tests keep direct
scanning-kernel oracles outside the solver library.
