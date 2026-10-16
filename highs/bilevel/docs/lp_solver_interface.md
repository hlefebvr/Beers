# Solver-neutral LP interface

Status: **design, stage 0 (2026-10-16).** Headers only:
[`highs/lp_iface/`](../../lp_iface/). No call site uses them yet. This note
replaces the earlier draft "Node-LP engine seam and a bilevel-owned dual
simplex". That draft was a node-LP-only seam whose contract was HiGHS-coupled
(`accepts(const Highs&)`, `solve(Highs&)`, ticks in HEkk units). From it this
design keeps leak routing, bitwise-neutral validation, the epoch idea, the
copied-HEkk engine as a possible future backend, and its sequencing
discipline.

## Why

| Driver | What the interface buys |
|---|---|
| A second LP solver | The CPLEX callable library is the reference second backend. Every LP solve in scope can be pointed at it without touching the caller. |
| Upstream isolation | Callers stop reaching into `Highs` internals (about 105 `getLpSolver()` calls outside `HighsLpRelaxation`, in 11 files of `highs/mip`). Fork-only simplex fast paths stay behind one class. |
| Boilerplate | The same three blocks are written out at every site: the tick clamp (a `kCallbackSimplexInterrupt` lambda comparing `cumulativeSyntheticTick()`, 14 sites), the cumulative time limit (`time_limit = getRunTime() + remaining`, about 22), and the thread swap (`runAuxiliary` / the `hgs_optimize` swap, about 20). Each becomes one field of a per-solve request. |

## Scope

Site IDs follow the LP solve-site inventory (35 sites). B17-B19 exist only on
the packing branches.

| In scope | Out of scope (stays on `Highs`) |
|---|---|
| M1 node LP (`HighsLpRelaxation::lpsolver`), M2 dive LPs, M5 complementarity LNS, M6 root probing; M3, M4, M7, M10, M12, M13 as they are reached; M11 λ-cleanup; B2-B14, B17-B19 auxiliary LPs | B1 KKT MIP, B15/B16 PADM QP/MIP blocks, Q1 QP phase-1, A1 top-level app model, P1 dead `HPresolve::debug`. M8 root race stays HiGHS-specific (a CPLEX backend would use its concurrent optimizer). M9 analytic centre stays HiGHS-specific (`run_centring` has no neutral meaning). |

## Location

`highs/lp_iface/`, included as `"lp_iface/..."` from the existing
`highs/` include root.

- **Not `highs/bilevel/`.** That tree compiles at C++17 (`highs/CMakeLists.txt`),
  but `highs/mip` builds at C++11 and must include the headers.
- **Not `highs/lp_data/`.** That is upstream's directory. A fork-owned
  directory keeps the upstream diff legible.
- **Not `highs/mip/`.** The bilevel auxiliary LPs are not MIP code.

The headers are C++11 with no templates. HiGHS style applies: `HighsInt`,
`HighsStatus`, and `k`-prefixed enumerators. CMake, Meson and Bazel
registration is a stage 1 task. Bazel already globs `**/*.h` but needs
`highs/lp_iface/*.cpp`.

The design note sits here, beside [`lp_groundwork.md`](lp_groundwork.md), because every fork
document that covers a shared layer lives in this directory.

| File | Content |
|---|---|
| `LpSolverTypes.h` | Status, method, toggle, start, threads, basis-status enums; `LpBasis`, `LpSparseVector`, `LpSettings`, `LpSolveRequest`, `LpSolveResult`; capability and hint bits; status/name helpers |
| `LpSolverInterface.h` | Abstract `LpSolverInterface`; selection functions `lpBackendAvailable`, `defaultLpBackend`, `createLpSolver` |
| `HighsLpBackend.h` | `HighsLpBackend` (forwarding implementation, bodies in stage 1), `HighsLpBackendConfig`, `HighsLpEntry` |

## Contract

| Rule | Detail |
|---|---|
| Object | One resident LP, edited incrementally and re-solved warm. |
| Vocabulary | Models are passed as `HighsLp`. `kHighsInf` / `kHighsIInf` are the sentinels and `HighsStatus` is the call outcome. These are plain lp_data containers every site already builds. No solver object appears in the neutral API. Basis, sparse vectors, statuses, requests and results are neutral types. |
| LP only | `loadModel` refuses a model with a non-continuous `integrality_`. Annotation channels (`bilevel_`, ...) are outside the contract: the HiGHS backend forwards them unchanged, so sites keep clearing them as they do today. |
| Settings vs request | `configure(LpSettings)` is sticky. `LpSolveRequest` is one solve: its limits and method/presolve/crossover overrides are applied, then **restored** after the solve. |
| "Leave alone" defaults | Every settings or request field has a default that changes nothing (negative tolerance, `kDefault`, `kHighsInf`, `kInherit`). A HiGHS backend wrapped around an already-configured LP therefore behaves bit for bit like that LP. This is the migration lever. |
| Per-solve limits | `time_limit` is wall seconds for this solve; the HiGHS backend adds `getRunTime()`. `work_limit` is relative and `work_deadline` absolute, both in work units, and the tighter one applies. `iteration_limit` and `ipm_iteration_limit` follow the same pattern. `objective_cutoff` is in the model's sense; stage 1 refuses a finite cutoff on a maximisation model. |
| Results | `LpSolveResult` holds scalars: status, raw status, objective, primal/dual solution status, basis validity, unscaled maximum infeasibilities, iterations, work, seconds. Vectors come from accessors (`colValues()` and similar): zero-copy for HiGHS, fetched once per solve elsewhere. |
| Validity | References and pointers returned by accessors are valid until the next mutating call on the same instance. |

### Status mapping

| `LpStatus` | `HighsModelStatus` | CPLEX `CPXgetstat` |
|---|---|---|
| `kNotSolved` | `kNotset` | (no solve) |
| `kOptimal` | `kOptimal`, `kModelEmpty` | `CPX_STAT_OPTIMAL` |
| `kInfeasible` | `kInfeasible` | `CPX_STAT_INFEASIBLE` |
| `kUnbounded` | `kUnbounded` | `CPX_STAT_UNBOUNDED` |
| `kUnboundedOrInfeasible` | `kUnboundedOrInfeasible` | `CPX_STAT_INForUNBD` |
| `kObjectiveCutoff` | `kObjectiveBound` | `CPX_STAT_ABORT_OBJ_LIM`, `CPX_STAT_ABORT_DUAL_OBJ_LIM` |
| `kIterationLimit` | `kIterationLimit` | `CPX_STAT_ABORT_IT_LIM` |
| `kTimeLimit` | `kTimeLimit` | `CPX_STAT_ABORT_TIME_LIM` |
| `kWorkLimit` | `kInterrupt` when the backend's own work stop fired | `CPX_STAT_ABORT_DETTIME_LIM` |
| `kInterrupted` | `kInterrupt` (caller flag or chained callback), `kHighsInterrupt` | `CPX_STAT_ABORT_USER` |
| `kUnknown` | `kUnknown`, `kObjectiveTarget` | `CPX_STAT_OPTIMAL_INFEAS`, `CPX_STAT_NUM_BEST`, `CPX_STAT_FEASIBLE`, `CPX_STAT_ABORT_PRIM_OBJ_LIM` |
| `kError` | `kLoadError`, `kModelError`, `kPresolveError`, `kSolveError`, `kPostsolveError`, `kMemoryLimit`, `kSolutionLimit` | anything else, or a nonzero return code |

`kUnknown` means the solve finished without a clean certificate. The caller
decides from `basis_valid` and the infeasibility maxima, as
`HighsLpRelaxation::run` does today. `native_status` keeps the raw code. A
migrated `switch` that separates statuses this table merges
(`kModelEmpty`, `kObjectiveTarget`) must either prove the merged case
unreachable or switch on `native_status`.

### Conventions: HiGHS vs CPLEX

| Topic | Neutral (= HiGHS public) | CPLEX, and what its backend does |
|---|---|---|
| Infinity | `kHighsInf` | `CPX_INFBOUND = 1e20`; values with \|v\| ≥ 1e20 map to ±inf both ways |
| Row value | activity `a_i x` | `CPXgetslack` gives `rhs - a_i x`; the backend converts (ranged rows follow the `'R'` definition) |
| Duals | `c - A^T y = d` in the model's sense | same (`CPXgetpi`, `CPXgetdj`) |
| Row bounds | `[row_lower, row_upper]` | sense, rhs and rngval. The backend always writes `'R'` with `rhs = lower` and `rngval = upper - lower ≥ 0`; one-sided rows use `'L'`/`'G'`, equalities `'E'`, free rows `'L'` with `rhs = CPX_INFBOUND`. A bound edit can change the sense (`CPXchgsense` + `CPXchgrhs` + `CPXchgrngval`) |
| Row basis status | describes the activity: `kLower` = at `row_lower` | describes the slack (`CPXgetbase` rstat). Fixed map: `'L'`: `CPX_AT_LOWER` ↔ `kUpper`. `'G'`/`'E'`: `CPX_AT_LOWER` ↔ `kLower`. `'R'`: `CPX_AT_LOWER` ↔ `kLower`, `CPX_AT_UPPER` ↔ `kUpper` |
| Column basis status | `kLower`/`kBasic`/`kUpper`/`kZero` | `CPX_AT_LOWER`/`CPX_BASIC`/`CPX_AT_UPPER`/`CPX_FREE_SUPER` |
| Basic header | variable index: `j` for column `j`, `num_col + i` for row `i` (HiGHS `getBasicVariablesArray`) | `CPXgetbhead` returns `-(i+1)` for rows; the backend translates |
| Logical column in `B` | `+e_i`. HEkk's logical carries bounds `[-upper, -lower]`, so its value is `-a_i x` | `+e_i` (slack). Tableau coefficients agree; logical values differ by `rhs` and sign, so callers use row activities, never logical values |
| Farkas ray | multipliers `w`: `(w^T A) x ≤ Σ w_i·(w_i>0 ? upper_i : lower_i)` has no solution in the column box. HiGHS: `w = -getDualRaySparse`, entry order kept | `CPXdualfarkas` (`y`, proof value); sign mapped by the backend |
| Basis payload | `LpBasis::scattered_dual_edge_weight` plus stamp (HiGHS: `dse_generation`, `dse_num_col`) | may carry `CPXgetdnorms` scattered by the header; or empty |

The `'R'`-row direction and the logical sign in `CPXbinvrow` are not
verified. A stage 5 fixture test must check them before any caller relies on
them (open question 1).

## Capability model and fallback rule

The core is required of every backend: load; incremental bound, cost and
coefficient edits; add/delete rows and columns; get/set basis; dual simplex;
the request limits; results; effort. Everything else is a bit in
`capabilities()`. Callers test `hasCapability()` before relying on one.

| Capability | When absent | Why this fallback |
|---|---|---|
| `kLpCapabilityFarkasRay` | **Refuse.** `getFarkasRay` gives `has_ray = false` and `kWarning`; the caller skips the proof (the node is still pruned) | A ray depends on the last pivot sequence, not on (model, basis); it cannot be rebuilt soundly |
| `kLpCapabilityTableau` | **HiGHS shadow** (stage 5 helper `LpHighsShadow`): load `model()` + `getBasis()` into a private `HighsLpBackend`, `setBasis` (factorises, no iterations), answer from it. The shadow lives for one epoch and is dropped on any edit, solve or basis change | Tableau rows are a pure function of (A, basis). Header and rows must come from the same object |
| `kLpCapabilityIterateSnapshot` | **Emulate** in the base class: save an `LpBasis`, restore with `setBasis` (same vertex, refactorised) | Correct; only performance and the trajectory change |
| `kLpCapabilityDualEdgeWeights` | `dualEdgeWeights()` returns `nullptr`; callers already handle that (`HighsTableauSeparator` falls back to fractionality order) | Scoring aid only |
| `kLpCapabilityBasisEdgeWeights` | Payload ignored; weights recomputed after `setBasis` | Performance only |
| Methods (`kLpCapabilityPrimalSimplex`, `Barrier`, `Crossover`, `FirstOrder`) | **Refuse** before any work: `kError`, `native_status = -1`; the caller retries with `kDefault` | Never substitute silently, or a measurement would be confounded |

General rule: fall back to HiGHS only for queries that are pure functions of
(model, basis). Emulate state that a basis reproduces. Refuse the rest.

## Effort normalisation

- **Unit.** One *LP work unit* is calibrated to equal one HEkk synthetic
  tick. The API never says "tick".
- **One conversion point.** `LpSolverInterface::effort()` returns
  `nativeEffort() / nativeEffortPerUnit()`. The non-virtual `solve()`
  converts `work_limit` and `work_deadline` into one native stop value and
  turns the native delta back into `result.work`. No other code converts.
- **HiGHS.** `nativeEffort()` is `cumulativeSyntheticTick()` and
  `nativeEffortPerUnit()` is exactly 1.0. Multiplying or dividing by 1.0 is
  exact, so every existing budget keeps its meaning bit for bit: `det_ticks_per_sec`, `firstlp_ticks_`,
  repair ratios, the DVS work model. Ticks still count simplex work only.
- **CPLEX.** Native effort is the accumulated `CPXgetdettime` delta around
  each call. The per-solve limit is `CPX_PARAM_DETTILIM = stop - now`.
  `nativeEffortPerUnit()` is a calibration constant: CPLEX deterministic
  ticks per HEkk tick, fitted on matched LP solves (stage 5). Re-tuning
  budgets is a separate, later task.
- **Seconds.** The `det_effort.hpp` conversion from units to seconds stays
  with the consumers, on top of units.

## Termination hook

| Source | Neutral | HiGHS backend | CPLEX backend |
|---|---|---|---|
| Work | `work_limit`, `work_deadline` | One `kCallbackSimplexInterrupt` callback that the backend owns: `user_interrupt = cumulativeSyntheticTick() > stop`. This is today's clamp predicate, so the stop iteration is the same | `CPX_PARAM_DETTILIM` |
| Wall | `time_limit` | `setTimeLimitFast(getRunTime() + limit)`, restored afterwards | `CPX_PARAM_TILIM` (already per call) |
| External | `interrupt` (`const std::atomic<bool>*`) | polled in the same callback; `kCallbackIpmInterrupt` started too when a flag is given | `CPXsetterminate` on a backend-owned `volatile int`, mirrored from the flag (open question 2) |
| HiGHS-only chain | `HighsLpBackend::setCallbackChain` | called after the backend's checks with the original arguments. Root racing chains here instead of calling `Highs::setCallback` | n/a |

The backend owns the `Highs` callback slot. Nobody else may call
`setCallback` on a wrapped `Highs`.

## Threads

`LpSettings::threads` is applied at solve time, because an instance can be
built on one thread and solved on another.

| Policy | HiGHS | CPLEX |
|---|---|---|
| `kInherit` | touch nothing (the node LP keeps its configured options) | backend default |
| `kSerial` | exactly `runAuxiliary`: `threads = auxiliarySolveThreads()`, `parallel = off` | `CPX_PARAM_THREADS = 1` |
| `kFixed` | `threads = num_threads`. Invalid on a scheduler thread of another size | `CPX_PARAM_THREADS = num_threads` |

`hgs_optimize`'s conditional swap-and-restore has the same effect as
`kSerial` for every serial auxiliary model: the solve is serial on the
calling thread.

## Backend-private tuning and escape hatches

| Mechanism | Purpose | Rule |
|---|---|---|
| Hints (`LpSolveRequest::hints`) | Neutral performance hints. `kLpHintNodeResolve` maps to `optimizeLpNodeResolve` | Never change the result contract; unknown hints are ignored |
| Configuration hatch `highsBackendOrNull()` | HiGHS-only set-up: `HighsLpBackendConfig` (entry `kRun`/`kOptimizeLp`, `passOptions`, profiling, barrier solver string), callback chain, frozen-randvec guard | May stay permanently. Used at set-up time, or for performance-only latches. Must never change what a solve means. Fast setters (`setObjectiveBoundFast`, `setTimeLimitFast`, `setSolverFast`) and the carry options are *implementation* of request fields or config, not API |
| Raw hatch `highsOrNull()` | The underlying `Highs` | Allowed only for (a) out-of-scope features (M8, M9, `setSolution` warm starts) and (b) not-yet-migrated code during stages 2-4. Each use carries `LPIFACE-HATCH(<site id>): <reason>`, handles `nullptr`, and reports mutations with `notifyExternalChange()`. The hatch count is tracked per stage and must fall |

## Ownership and lifetime

- One instance per LP per worker, owned by value (`std::unique_ptr`) by the
  object that owns the LP today: `HighsLpRelaxation`, `LambdaCleanupWorker`,
  a heuristic.
- No shared mutable state between instances and no statics in the backends.
  Parallel tree search (`parallel_tree_search.md`) keeps per-worker
  relaxations built by `clone()`. `clone()` repeats the relaxation copy
  constructor's recipe: `passOptions`, `passModel(getLp())`,
  `setBasis(getBasis())`.
- An instance is never used by two threads at once. It may move between
  threads; that is why the thread policy is applied at solve time.
- Epochs, from the old draft: a backend may keep private resident state
  (a copied HEkk engine, a CPLEX shadow). It drops that state at
  structure, basis or option changes. `notifyExternalChange` is how a hatch
  user reports those changes.

## Call mapping

| Interface | HiGHS (`HighsLpBackend`) | CPLEX |
|---|---|---|
| construct / `clone` | `Highs`; `output_flag=false`, `passOptions`, `passModel`, `setBasis` | `CPXopenCPLEX` + `CPXcreateprob` / `CPXcloneprob` |
| `configure` | `setOptionValue` (tolerances, `random_seed`, `output_flag`, `presolve`, `solver`/`simplex_strategy`) | `CPXsetdblparam`/`CPXsetintparam`: `EPRHS`, `EPOPT`, `RANDOMSEED`, `SCRIND`, `PREIND`, `LPMETHOD` |
| `loadModel` | `passModel(HighsLp)` | `CPXcopylp` (+ `CPXchgobjoffset`) |
| `changeObjectiveSense` / `Offset` | `changeObjectiveSense` / `changeObjectiveOffset` | `CPXchgobjsen` / `CPXchgobjoffset` |
| `changeColCosts[Range]` | `changeColsCost(set)` / `(from,to)` | `CPXchgobj` |
| `changeColBounds[Range]` | `changeColsBounds(set)` / `(from,to)` | `CPXchgbds` (`'L'`,`'U'`) |
| `changeRowBounds[Range]` | `changeRowsBounds(set)` / `(from,to)` | `CPXchgsense` + `CPXchgrhs` + `CPXchgrngval` |
| `changeCoefficient` | `changeCoeff` | `CPXchgcoef` |
| `addRows` / `addCols` | `addRows` / `addCols` | `CPXaddrows` / `CPXaddcols` |
| `deleteRowsRange` / `Mask` | `deleteRows(from,to)` / `deleteRows(mask)` | `CPXdelrows` / `CPXdelsetrows` (same in/out mask contract) |
| `deleteColsRange` / `Mask` | `deleteCols(from,to)` / `deleteCols(mask)` | `CPXdelcols` / `CPXdelsetcols` |
| `getBasis` / `setBasis` | `getBasis` / `setBasis` with `alien = !exact`, payload ↔ DSE fields | `CPXgetbase` / `CPXcopybase` (+ `CPXgetdnorms` / `CPXcopydnorms`) |
| `basisValid` | `getBasis().valid` | `CPXsolninfo` (`solntype == CPX_BASIC_SOLN`) |
| `clearSolverState`, `kCold` | `clearSolver` | `CPX_PARAM_ADVIND = 0` for the next solve |
| `solve` | `run` or `optimizeLp` / `optimizeLpNodeResolve` per `HighsLpEntry` and hint | `CPXlpopt`, `CPXdualopt`, `CPXprimopt`, `CPXbaropt` (`BARCROSSALG`) |
| limits | `setTimeLimitFast`, `setObjectiveBoundFast`, `simplex_iteration_limit`, `ipm_iteration_limit`, callback | `TILIM`, `DETTILIM`, `ITLIM`, `BARITLIM`, `OBJULIM`/`OBJLLIM`, `CPXsetterminate` |
| status, objective | `getModelStatus`, `getInfo()` | `CPXgetstat`, `CPXgetobjval`, `CPXsolninfo` |
| infeasibility maxima | `info.max_primal/dual_infeasibility` | `CPXgetdblquality` (`CPX_MAX_PRIMAL_INFEAS`, `CPX_MAX_DUAL_INFEAS`) |
| iterations | `info.simplex/ipm/crossover_iteration_count` | `CPXgetitcnt`, `CPXgetbaritcnt`, `CPXgetcrossp*cnt` + `CPXgetcrossd*cnt` |
| vectors | `getSolution()` fields | `CPXgetx`, `CPXgetdj`, `CPXgetslack` (activity derived), `CPXgetpi` |
| `effort` | `cumulativeSyntheticTick()` / 1.0 | Σ `CPXgetdettime` deltas / calibration |
| `getFarkasRay` | `getDualRaySparse`, negated | `CPXdualfarkas` |
| `hasFactorization` | `hasInvert` | `CPXsolninfo` basic solution present |
| `basicHeader` | `getBasicVariablesArray` | `CPXgetbhead`, translated |
| `basisInverseRow` | `getBasisInverseRowSparse` | `CPXbinvrow` |
| `tableauRow` / `tableauColumn` | `getReducedRow` / `getReducedColumn` | `CPXbinvarow` / `CPXbinvacol` |
| `dualEdgeWeights` | `getDualEdgeWeights` | `CPXgetdnorms` |
| `saveIterate` / `restoreIterate` | `putIterate` / `getIterate` | not declared; base emulation, or basis + `CPXgetdnorms` / `CPXcopydnorms` |
| `highsBackendOrNull` / `highsOrNull` | `this` / `&highs_` | `nullptr` / `nullptr` |

## Selection

`createLpSolver(kind)` returns a fresh, empty instance, or `nullptr` when
the backend is not compiled in. `lpBackendAvailable(kCplex)` is true only
with the optional target. `defaultLpBackend()` returns `kHighs`.
**No user-facing option yet.** The proposal for stage 5 is a HiGHS option
`lp_backend` (`highs` | `cplex`, default `highs`), read by the MIP layer from
`options_mip_` and exposed as a `highs-bilevel` flag. Its
`solver_options.md` row lands in the same commit, and a value not compiled
in is rejected at option validation. Nothing selects per site except the
out-of-scope rule above.

## Stage plan

| Stage | Content | Validation |
|---|---|---|
| 0 | This note and the headers | Headers compile at `-std=c++11` and `-std=c++17` with `-fsyntax-only`; links checked |
| 1 | `.cpp` bodies, HiGHS backend, unit tests, build registration. **No call site changes** | Unit tests (brief below); full `ctest`. A diff check proves nothing outside the new files and build lists changed, so behaviour is bitwise neutral by construction |
| 2 | `HighsLpRelaxation` holds `std::unique_ptr<LpSolverInterface>` (M1, M2, M5, M6). Close the 105 `getLpSolver()` leaks with neutral accessors on the relaxation (bounds, costs, basis, solution reads, effort, tableau). Move the frozen-randvec guard into the backend. M8/M9 use the raw hatch | **Bitwise neutral.** Full CI suite. Node-LP replay digests identical, where the trace tooling (#14) has landed. Default-behaviour control (the eight-instance set used for PR #23, including a `mip-lp` case): identical status, primal/dual bounds, nodes, LP iterations and ticks, at `-j 1` and `-j 2`. Plain-HiGHS `unit_tests` (shared layer). Any difference is a routing bug, not noise |
| 3 | λ-cleanup LP (M11) | Bitwise neutral on cleanup-active instances at `-j 1` and `-j 2` (the threads policy replaces `runAuxiliary`); `hbs_*` suite; a gate-fired check that the cleanup ran |
| 4 | Bilevel auxiliary LPs (B2-B14, B17-B19). Port `hgs_aux_lp` / `hgs_optimize` into an `LpSettings` preset; delete the per-site clamp, time-limit and thread code | Per helper: bitwise neutral on an instance where it fires (`--require` its log line); `hbs_*` suite; `mip-lp` A/B. B12's hand pivot also needs a tableau-column regression |
| 5 | CPLEX backend as an optional CMake target (`-DLP_IFACE_CPLEX=ON`, `CPLEX_ROOT`); default builds stay CPLEX-free. `lp_backend` option. `LpHighsShadow` | Conformance: the stage 1 tests run over every available backend, in a runtime loop. Fixture tests for row-sense, ranged-row, free-row and basis-status round trips, Farkas validity, `B^{-1}B = I`. Calibration of `nativeEffortPerUnit`. Matched-run sweep (`highs` vs `cplex`) under the evaluation repo's methodology |

## Stage 1 implementation brief

### Files to create

| File | Content |
|---|---|
| `highs/lp_iface/LpSolverTypes.cpp` | `LpBasis::clear`; `LpSparseVector::setup` (resize `array` to `dim`, zero-filled; `index` to `dim`; `count = 0`) and `clear` (zero `array[index[k]]` for `k < count`, `count = 0`); `lpStatusFromHighs` per the table, `kInterrupt` → `kInterrupted`; `lpStatusToString`; `lpBackendName` / `lpBackendFromString` (`"highs"`, `"cplex"`) |
| `highs/lp_iface/LpSolverInterface.cpp` | Constructor and destructor. `solve()`: `stop = min(work_limit < inf ? effort_native_now + work_limit * perUnit : inf, work_deadline < inf ? work_deadline * perUnit : inf)`; `before = nativeEffort()`; `solveNative`; `result.work = (nativeEffort() - before) / perUnit`; store `last_result_`. Default optional methods refuse (`kWarning`, `has_ray = false`, `nullptr`, `false`). Emulated `saveIterate` / `restoreIterate` via `getBasis` / `setBasis`; `dropEmulatedIterate`. Default `notifyExternalChange` drops the emulated iterate on `kLpExternalChangeStructure`. Hatches return `nullptr`. `lpBackendAvailable`, `defaultLpBackend`, `createLpSolver` (`kHighs`: `new HighsLpBackend()`; `kCplex`: `nullptr` plus an error string) |
| `highs/lp_iface/HighsLpBackend.cpp` | See the forwarding table |
| `check/TestLpSolverInterface.cpp` | Catch tests tagged `[lp_iface]` |

`effort_native_now` must be read inside `solve()` immediately before
`solveNative`, so a relative limit means "from this solve's start".

Do not add `std::make_unique`, generic lambdas or any C++14 feature: these
translation units compile at C++11.

### Registration

| File | Change |
|---|---|
| `cmake/sources.cmake` | add the three `.cpp` files to `highs_sources` and the three `.h` files to `highs_headers` |
| `highs/meson.build` | add the three `.cpp` files to the source list |
| `BUILD.bazel` | add `"highs/lp_iface/*.cpp"` to the `:highs` `srcs` glob (headers are already covered by `**/*.h`) |
| `check/CMakeLists.txt` | add `TestLpSolverInterface.cpp` to `TEST_SOURCES` (CMake only, like `TestAuxiliarySolve.cpp`) |

### HiGHS backend forwarding

| Method | Behaviour |
|---|---|
| constructor | if `silent`: `setOptionValue("output_flag", false)`; then `passOptions(*options)` if non-null; then `setProfiling(profiling)` if non-null (the order of the relaxation copy constructor) |
| `capabilities` | every bit |
| `clone` | new backend with the same `config_` (`options = nullptr`), then exactly `setOptionValue("output_flag", false)`, `passOptions(highs_.getOptions())`, `passModel(highs_.getLp())`, `setBasis(highs_.getBasis())`, unconditionally and in this order. Copy `settings_`; do **not** copy the callback chain |
| `configure` | store `settings_`; for each field that is not "leave alone", `setOptionValue`. `kDualSimplex` sets `solver = simplex` and `simplex_strategy = kSimplexStrategyDual`; `kPrimalSimplex` the same with `kSimplexStrategyPrimal`; `kBarrier` sets `solver = config_.barrier_solver`; `kFirstOrder` sets `solver = pdlp` |
| `loadModel` | refuse a non-continuous integrality (`kError`, model untouched); otherwise `passModel(lp)` / `passModel(std::move(lp))`; `dropEmulatedIterate()` |
| edits | one-to-one per the call-mapping table, return status passed through. Structural edits (`add*`, `delete*`, `changeCoefficient`) call `dropEmulatedIterate()` |
| `getBasis` | `fromHighsBasis(highs_.getBasis(), basis)`: `valid`; `exact = !alien`; statuses by cast; `payload_backend = kHighs`; weights, `payload_stamp = dse_generation`, `payload_stamp_cols = dse_num_col` |
| `setBasis` | `toHighsBasis` into a `HighsBasis` (`alien = !exact`; payload only if `payload_backend == kHighs`), then `highs_.setBasis(hb)` |
| `basisValid` / `clearSolverState` | `getBasis().valid` / `clearSolver()` |
| `solveNative` | 1. If `kCold`: `clearSolver()`. 2. Refusals (finite cutoff on a maximisation model; method without capability): `kError`, no solve. 3. `applyRequest`: for each non-default field, save the old option value and set the new one (`setTimeLimitFast(getRunTime() + limit)`, `setObjectiveBoundFast`, `setOptionValue` for iteration limits, `presolve`, `run_crossover`, `simplex_strategy`, `setSolverFast`). Thread policy: `kSerial` as `runAuxiliary`, `kFixed` sets `threads`; neither is restored. 4. `armCallback`: install the one callback lazily; `startCallback(kCallbackSimplexInterrupt)` when a work stop, flag or chain is active; stop it when none is. 5. Start the steady clock; call `run()` or `optimizeLp()`, or `optimizeLpNodeResolve()` with `kOptimizeLp` and `kLpHintNodeResolve`. 6. `restoreRequest`. 7. `fillResult` (below) |
| callback body | `fired = cumulativeSyntheticTick() > work_stop_`; `flag = interrupt_ && interrupt_->load(std::memory_order_relaxed)`; `user_interrupt = fired \|\| flag`; record which one fired; then `chain_` if set. Its `user_interrupt` is OR-ed in and counts as `kInterrupted` |
| `fillResult` | status = `lpStatusFromHighs(getModelStatus())`, with `kInterrupt` → `kWorkLimit` if the work stop fired; `native_status`; `objective = info.objective_function_value`; primal/dual status from `info.primal/dual_solution_status`; `basis_valid = info.basis_validity == kBasisValidityValid`; infeasibility maxima; the three iteration counts; seconds |
| vectors, objective | `getSolution()` fields; `getInfo().objective_function_value` |
| `getFarkasRay` | `getDualRaySparse(has, scratch_)` (`scratch_` set up to `num_row`); copy `index[k]` in order, `array[i] = -scratch_.array[i]` |
| tableau | `hasInvert`; `getBasicVariablesArray`; `getBasisInverseRowSparse` → copy in order; `getReducedRow(position, row.array.data(), &row.count, row.index.data(), binv ? binv->array.data() : nullptr)`; `getReducedColumn` likewise |
| weights, iterate | `getDualEdgeWeights`; `putIterate` / `getIterate` |
| `notifyExternalChange` | base behaviour (the `Highs` holds all state) |

### Unit tests (`check/TestLpSolverInterface.cpp`, `[lp_iface]`)

Fixtures: the 2×1 LP from `TestAuxiliarySolve.cpp`; `avgas` (`check/Avgas.h`);
an infeasible LP; an unbounded LP; an LP with ranged, equality and free rows;
`check/instances/adlittle.mps` (enough iterations for limits).

| Test | Asserts |
|---|---|
| `LpIfaceStatusMap` | every `HighsModelStatus` from `kMin` to `kMax` maps as in the table; names are distinct |
| `LpIfaceSelection` | name round trip; unknown name rejected; `kHighs` available, `kCplex` not; `createLpSolver(kCplex) == nullptr` with an error; `kind()` |
| `LpIfaceForwardingBitwise` | the same scripted sequence (load, solve, set and range bound edits, cost edits, `addRows`, `deleteRowsMask`, warm re-solve, cold solve, basis round trip) on a raw `Highs` and on `HighsLpBackend`, for each fixture and for both entries: `==` on statuses, objective, all four vectors, iteration counts, basis statuses, and `effort() == cumulativeSyntheticTick()` |
| `LpIfaceRequestRestores` | after a solve with every override set, every touched option equals its pre-solve value |
| `LpIfaceLimits` | `iteration_limit = 1` → `kIterationLimit`. A cutoff below the optimum → `kObjectiveCutoff`. A finite cutoff on a maximisation model → `kError` with effort unchanged |
| `LpIfaceWorkClamp` | `work_limit` tiny → `kWorkLimit`; the iterations and ticks equal a raw `Highs` with today's clamp lambda at `stop = ticks_before + limit`; `work_deadline` gives the same result |
| `LpIfaceInterrupt` | a preset flag → `kInterrupted`, not `kWorkLimit`; a chained callback is invoked, and its interrupt → `kInterrupted` |
| `LpIfaceEffort` | `effort()` is monotone across `loadModel` / `clearSolverState`; `result.work` equals the delta |
| `LpIfaceFarkas` | on the infeasible LP, `has_ray`; multipliers are the exact negation of the raw ray, in the same order; the proof inequality is violated over the column box |
| `LpIfaceTableau` | `basicHeader` matches `getBasicVariables` after translation; `tableauColumn` of each basic structural is the unit vector at its position; `tableauRow` is bitwise equal to raw `getReducedRow` |
| `LpIfaceBasisRoundTrip` | get → set → get keeps statuses and payload; the warm re-solve takes 0 iterations; an incomplete basis with `exact = false` is repaired like an alien basis |
| `LpIfaceIterate` | save, edit, solve, restore, solve matches the raw `putIterate` / `getIterate` sequence bitwise. A test-only subclass that masks the capability exercises the base emulation (optimum regained) |
| `LpIfaceClone` | the clone solves bitwise like the raw copy recipe; its effort starts at 0 |
| `LpIfaceThreads` | `kSerial` solves on a fresh `std::thread` and on a `-j 2` scheduler worker (pattern from `TestAuxiliarySolve.cpp`) |
| `LpIfaceRefusals` | integer column → `kError`; the base default optional methods refuse as specified (test-only subclass calling `LpSolverInterface::` versions) |

### Validation commands

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BILEVEL=ON -DBUILD_TESTING=ON
cmake --build build -j 3
./build/bin/unit_tests "[lp_iface]"
ctest --test-dir build --output-on-failure
ctest --test-dir build -R hbs --output-on-failure --no-tests=error
git diff --stat origin/bilevel -- . ':!highs/lp_iface' ':!check/TestLpSolverInterface.cpp' \
  ':!cmake/sources.cmake' ':!highs/meson.build' ':!BUILD.bazel' ':!check/CMakeLists.txt' \
  ':!highs/bilevel/docs' ':!highs/bilevel/README.md'   # must be empty
```

Also confirm that no existing translation unit references the new symbols,
for example by grepping `lp_iface/` includes outside the new files and the
test.

### Must not change in stage 1

No existing `.h` or `.cpp` outside `highs/lp_iface/`; no call site; no
`Highs.h` edit; no `HighsOptions` entry; no environment variable; no
`solver_options.md` row (there is no knob); no change to the bilevel tree
beyond docs. The commit subject is `lp: implement HiGHS LP backend` (one
commit, or two if the tests are split off).

## Open questions

1. **CPLEX ranged rows and slack sign.** The `CPX_AT_UPPER` direction for
   `'R'` rows and the logical's sign in `CPXbinvrow` / `CPXbinvarow` need a
   fixture test against a real CPLEX before stage 5 callers rely on them.
2. **CPLEX interrupt.** `CPXsetterminate` takes a `volatile int*`, not an
   atomic. Choose between a backend-owned flag mirrored by a watcher, or a
   legacy LP callback (`CPXsetlpcallbackfunc`) that polls the atomic.
   Measure the latency.
3. **CPLEX environment per instance.** `CPXopenCPLEX` per worker costs time
   and possibly a license token; one shared environment shares parameters.
   Decide between one environment per worker plus `CPXcloneprob` and a
   parameter-set-per-solve scheme.
4. **Work-unit calibration.** It is unclear whether one constant suffices
   across families: ticks are about 13× better than iterations as a time
   proxy (`determinism.md`), and how CPLEX dettime compares is unknown.
   Stage 5 measures this before any budget is re-tuned.
5. **`LpBasis` conversion cost.** The node LP stores bases per node.
   Stage 2 must measure the extra copy and decide whether node storage moves
   to `LpBasis` (preferred) or the relaxation keeps `HighsBasis` behind the
   configuration hatch.
6. **M7 IPM recovery.** It runs inside `HighsLpRelaxation::run`. Either
   migrate it in stage 2 as a second instance (`kBarrier`,
   `ipm_iteration_limit`), or keep it on the raw hatch with M8.
7. **Interaction with PR #23 and the copied-HEkk engine.** A bilevel-owned
   dual simplex becomes a third backend (`kHighsEngine`) behind the same
   interface, with the old draft's epoch and handoff rules. It is not
   scheduled; the hunk audit of the existing simplex divergence remains its
   prerequisite.

Related: [lp_groundwork.md](lp_groundwork.md),
[node_lp_fast_lanes.md](node_lp_fast_lanes.md),
[root_lp_racing.md](root_lp_racing.md),
[parallel_tree_search.md](parallel_tree_search.md),
[determinism.md](determinism.md),
[solver_options.md](solver_options.md),
[measured_negatives.md](measured_negatives.md).
