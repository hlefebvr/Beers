# Solver-neutral LP interface

Status: **stage 5b (2026-10-17).** Headers, `.cpp` bodies of the HiGHS
backend (the only standard backend), the factory every site builds its LPs
with ([Stage 5b](#stage-5b-one-factory-for-every-site)), and
`[lp_iface]` unit tests in [`beers/lp_iface/`](../lp_iface/). The MIP layer's node LP
(`HighsLpRelaxation`: M1 and the M2-M7 LPs built from it), the
λ-cleanup LP (M11), the certification repair LP (M10) and the SD root
aggregate's probe and EF LPs (M12, M13) run on the interface; every MIP-layer
LP solve does except the out-of-scope M9 (M8, the root race, joined with the
[neutral race](#root-race-on-the-interface)). So do the bilevel
auxiliary LPs (B2-B14 and the follower recession check); the KKT MIP (B1) and
PADM's MIP and QP blocks (B15/B16) stay on `Highs`; PADM's continuous linear
blocks run on the interface ([PADM blocks](#padm-continuous-blocks-on-the-interface)). Where the implementation departs from the
briefs below, see [Stage 1 deviations](#stage-1-deviations),
[Stage 2](#stage-2-node-lp-on-the-interface),
[Stage 3](#stage-3-λ-cleanup-lp-on-the-interface),
[Stage 4a](#stage-4a-repair-and-sd-root-lps-on-the-interface),
[Stage 4b](#stage-4b-bilevel-auxiliary-lps-on-the-interface) and
[Stage 5b](#stage-5b-one-factory-for-every-site); the contract details found by
the conformance tests are in
[Conformance and contract details](#conformance-and-contract-details). This note
replaces the earlier draft "Node-LP engine seam and a bilevel-owned dual
simplex". That draft was a node-LP-only seam whose contract was HiGHS-coupled
(`accepts(const Highs&)`, `solve(Highs&)`, ticks in HEkk units). From it this
design keeps leak routing, bitwise-neutral validation, the epoch idea, the
copied-HEkk engine as a possible future backend, and its sequencing
discipline.

## Why

| Driver | What the interface buys |
|---|---|
| Backend independence | Every LP solve in scope goes through one neutral class, so a backend can be added or swapped without touching the caller. The node-engine composite ([below](#node-engine-composite)) is built on the same interface. |
| Upstream isolation | Callers stop reaching into `Highs` internals (about 105 `getLpSolver()` calls outside `HighsLpRelaxation`, in 11 files of `highs/mip`). HiGHS-only set-up stays behind one class. |
| Boilerplate | The same three blocks are written out at every site: the tick clamp (a `kCallbackSimplexInterrupt` lambda comparing `cumulativeSyntheticTick()`, 14 sites), the cumulative time limit (`time_limit = getRunTime() + remaining`, about 22), and the thread swap (`runAuxiliary` / the `hgs_optimize` swap, about 20). Each becomes one field of a per-solve request. |

## Scope

Site IDs follow the LP solve-site inventory (35 sites). B17-B19 exist only on
the packing branches.

| In scope | Out of scope (stays on `Highs`) |
|---|---|
| M1 node LP (`HighsLpRelaxation::lpsolver`), M2 dive LPs, M5 complementarity LNS, M6 root probing; M3, M4, M7, M10, M12, M13 as they are reached; M11 λ-cleanup; B2-B14, B17-B19 auxiliary LPs | B1 KKT MIP, B15/B16 PADM QP/MIP blocks, Q1 QP phase-1, A1 top-level app model, P1 dead `HPresolve::debug`. M8 root race was HiGHS-specific until the [neutral race](#root-race-on-the-interface); its lanes are now interface instances of the selected backend. M9 analytic centre stays HiGHS-specific (`run_centring` has no neutral meaning). |

## Location

`beers/lp_iface/`, included as `"lp_iface/..."` from the existing
`highs/` include root.

- **Not `beers/`.** That tree compiles at C++17 (`highs/CMakeLists.txt`),
  but `highs/mip` builds at C++11 and must include the headers.
- **Not `highs/lp_data/`.** That is upstream's directory. A fork-owned
  directory keeps the upstream diff legible.
- **Not `highs/mip/`.** The bilevel auxiliary LPs are not MIP code.

The headers are C++11 with no templates and `k`-prefixed enumerators. The
neutral layer (`LpSolverTypes`, `LpSolverInterface`) includes only the
standard library and names no HiGHS type, function or option (see
[Neutral types](#neutral-types-and-the-backend-boundary)). Register sources and headers
in `cmake/sources.cmake`; CMake is the only supported build system.

The design note sits here, beside [`lp_groundwork.md`](lp_groundwork.md), because every fork
document that covers a shared layer lives in this directory.

| File | Content |
|---|---|
| `LpSolverTypes.h` | `LpIndex`, `LpCount`, `kLpInf`, `kLpInfiniteBound`, `kLpCountInf`; `LpReturn`, `LpSense`, `LpBackendKind`, status, method, toggle, start, threads, basis-status enums; `LpModel`, `LpBasis`, `LpSparseVector`, `LpSettings`, `LpSolveRequest`, `LpSolveResult`; capability and hint bits; name helpers |
| `LpSolverTypes.cpp` | `lpWorseReturn`, `LpModel::consistent` / `clear`, `LpBasis::clear`, `LpSparseVector::setup` / `clear`, the name helpers |
| `LpSolverInterface.h` | Abstract `LpSolverInterface`; declarations of `createLpSolver` and `defaultLpNodeEngine` |
| `LpSolverInterface.cpp` | The non-virtual `solve()` (work-unit conversion, method-limit refusals), the default optional methods, the emulated iterate |
| `LpSolverFactory.cpp` | The selection functions. The only neutral-API translation unit that knows the concrete backends |
| `HighsLpBackend.h` | `HighsLpBackend` (the HiGHS adapter: forwarding, conversions, status mapping, HiGHS-only set-up), `HighsLpBackendConfig`, `HighsLpEntry` |
| `HighsLpBackend.cpp` | The adapter's bodies: forwarding, callback, request apply/restore, conversions, `statusFromHighs`, layout `static_assert`s |
| `BeersLpBackend.{h,cpp}` | `BeersLpBackend`, the node-engine composite: Beers LP over one standard backend (section [Node engine composite](#node-engine-composite)) |
| `BeersLpRoute.{h,cpp}`, `BeersLpBackendReport.cpp`, `BeersLpNodeState.h`, `BeersLpStartStore.{h,cpp}`, `BeersLpCleanupLane.{h,cpp}`, `BeersLpEditLog.h` | The composite's private node-engine route and cleanup lane (map: [beers_lp.md, section 1.2](beers_lp.md#12-files-and-classes)); `BeersLpBackend.h` holds them behind pointers |
| `LpRouteTally.{h,cpp}` | The process-wide tally of route decisions (diagnostics; the solving report's `LP routes` rows) |

## Contract

| Rule | Detail |
|---|---|
| Object | One resident LP, edited incrementally and re-solved warm. |
| Vocabulary | Only neutral types: models are `LpModel`, the index type is `LpIndex`, the sentinels are `kLpInf` / `kLpCountInf` and `LpReturn` is the call outcome. Nothing in the neutral API names a solver, a solver type or a solver option. |
| Model access | No model *object* is returned. Callers query `numCols`, `numRows`, `numNonzeros`, `objectiveSense`, `objectiveOffset`, `getColCosts`, `getColBounds`, `getRowBounds`, `getColumn`, `getRow`, `getModel`, or read the zero-copy views `colCostData`, `colLowerData`, `colUpperData`, `rowLowerData`, `rowUpperData` and `colwiseMatrixData` (stage 2: the node LP's hot reads). A backend without native arrays keeps a cache for the views, refreshed after its own edits. |
| LP only | `LpModel` has continuous variables only, so there is nothing to refuse; `loadModel` refuses an inconsistent `LpModel` (`kError`, instance untouched). The HiGHS adapter's `loadHighsLp` and `fromHighsLp` refuse a non-continuous `integrality_`. Annotation channels (`bilevel_`, ...) are outside the contract: `loadHighsLp` forwards them unchanged, `fromHighsLp` drops them. |
| Settings vs request | `configure(LpSettings)` is sticky. `LpSolveRequest` is one solve: its limits and method/presolve/crossover overrides are applied, then **restored** after the solve. |
| "Leave alone" defaults | Every settings or request field has a default that changes nothing (negative tolerance, `kDefault`, `kLpInf`, `kLpCountInf`, `kInherit`). A HiGHS backend wrapped around an already-configured LP therefore behaves bit for bit like that LP. This is the migration lever. |
| Per-solve limits | `time_limit` is wall seconds for this solve; the HiGHS backend adds `getRunTime()`. `work_limit` is relative and `work_deadline` absolute, both in work units, and the tighter one applies. `iteration_limit` and `ipm_iteration_limit` follow the same pattern. `objective_cutoff` is in the model's sense and **advisory**: the backend may stop with `kObjectiveCutoff`, or may not (see [Stage 1 deviations](#stage-1-deviations)); stage 1 refuses a finite cutoff on a maximisation model. |
| Method limits | `honoursWorkLimit(method)` and `honoursInterrupt(method)` say whether a method stops at the work limit and polls the interrupt flag. `solve()` refuses (`kError`, `native_status = -1`, no side effect) a finite `work_limit` / `work_deadline` or an `interrupt` flag the method cannot honour. `kDefault` asks about the configured method; a configuration that lets the backend choose counts only if every method it may pick honours the limit. A backend may count only part of a method's work, documented per backend; a method honours the work limit when it stops within its counted part once that passes the limit (since stage 4b; `honoursWorkLimit(method, crossover)` takes the request's crossover toggle, which can decide whether a counted part runs). `countsAllWork(method, crossover)` tells a caller whether an honoured limit bounds the whole solve (HiGHS: simplex only). HiGHS: simplex honours both; barrier (IPX, HiPO) honours the flag (`kCallbackIpmInterrupt`), and the work limit whenever crossover can run (its counted part is the simplex clean-up after crossover, which polls `kCallbackSimplexInterrupt`; the interior point and IPX's own crossover count no ticks), not without crossover; PDLP honours neither; `solver = "choose"` is simplex on HiGHS's LP path (`useIpm` in `HighsSolve.cpp`), so it honours both. |
| Results | `LpSolveResult` holds scalars: status, raw status, objective, primal/dual solution status, basis validity, unscaled maximum infeasibilities, iterations, work, seconds. Iteration counts are per solve: 0 for a method that did not run in it, -1 only when no solve ran (refusal). Vectors come from accessors (`colValues()` and similar): zero-copy for HiGHS, fetched once per solve elsewhere. A Farkas ray may be absent after `kInfeasible` (`has_ray = false` with `kOk`). |
| Validity | References and pointers returned by accessors are valid until the next mutating call on the same instance. |

### Neutral types and the backend boundary

| Neutral | Purpose | HiGHS adapter conversion |
|---|---|---|
| `LpIndex` (`int`) | Row/column index and count | `HighsInt`. Same type in a default build: index arrays are passed through, no copy. The adapter alone would also work in a `HIGHSINT64` build, converting through scratch buffers (one copy per indexed edit, `basicHeader`, `tableauRow` index list, masks, the matrix view); `sizeof(LpIndex) <= sizeof(HighsInt)` is asserted. The library as a whole does not build that way: the bilevel layer static_asserts `HighsInt == int` (`highs_model_ops.h`), and since stage 2 the MIP layer does too (`HighsLpRelaxation.cpp` asserts `LpIndex == HighsInt`, because it hands its `HighsInt` index arrays to the interface unconverted; since stage 4a so does `HighsSdRootAggregate.cpp`, for the EF's block rows). Supporting `HIGHSINT64` would mean converting at those sites as well |
| `LpCount` (`int64_t`), `kLpCountInf` | Iteration limits and counts | Limits clamp to `kHighsIInf`; counts widen exactly |
| `kLpInf` | Infinite bound, "no limit"; the value backends report | Both are `numeric_limits<double>::infinity()`; equality is asserted at construction (not a constant expression in C++11) |
| `kLpInfiniteBound` (`1e20`) | Input threshold: every bound with \|v\| ≥ 1e20 is infinite | HiGHS's `infinite_bound` default is 1e20. The HiGHS adapter resets any other `infinite_bound` to 1e20 after passing options (constructor, `passHighsOptions`) and reports `kWarning` (`constructionStatus()` for the constructor) |
| `LpReturn` (`kOk`, `kWarning`, `kError`) | Call outcome | `returnFromHighs(HighsStatus)` |
| `LpSense` | Objective sense | `ObjSense` (`kMinimize = 1`, `kMaximize = -1` there), mapped explicitly |
| `LpBasisStatus` | Basis status | `HighsBasisStatus`: same numbering and size, `static_assert`ed in `HighsLpBackend.cpp`; converted by cast |
| `LpModel` | Column-wise LP: costs, bounds, CSC matrix, sense, offset | `toHighsLp` / `fromHighsLp`. `loadModel(const LpModel&)` copies into a `HighsLp`; `loadModel(LpModel&&)` moves the vectors (index vectors too, when `LpIndex == HighsInt`). Values round-trip exactly (tested) |
| `LpSparseVector` | Dense array plus index list | Filled element-wise from `HVector` (ray, `B^{-1}` rows), or directly by `getReducedRow` |
| `LpBasis` | Statuses plus an opaque payload (`payload_backend`, default `kNone`; `payload_values`; `payload_tags[2]`) whose layout the owning backend defines | `toHighsBasis` / `fromHighsBasis`. The HiGHS backend writes no payload (`payload_backend = kNone`, no values, tags -1) and drops any payload it is given |
| `LpStatus` | Solve outcome | `statusFromHighs(HighsModelStatus)`, the table below |

The neutral layer names no solver: the `LpBackendKind` enumerator
`kDefault` and its string `"default"` identify the default backend. A
check that runs with the stage validation, case-insensitive since stage 2:
`grep -niE 'highs|ekk|synthetic' beers/lp_iface/LpSolverTypes.*
beers/lp_iface/LpSolverInterface.*` prints only the allowed exceptions
listed under [Stage 2 validation](#validation).

The HiGHS adapter class may use HiGHS names and types in its own public
methods (`passHighsOptions`, `toHighsBasis`, `loadHighsLp`, `highs()`).

### Status mapping

The mapping lives in the backend (`HighsLpBackend::statusFromHighs`), not
in the neutral layer.

| `LpStatus` | `HighsModelStatus` |
|---|---|
| `kNotSolved` | `kNotset` |
| `kOptimal` | `kOptimal`; `kModelEmpty` whose rows all admit 0 |
| `kInfeasible` | `kInfeasible`; `kModelEmpty` with a row that excludes 0 |
| `kUnbounded` | `kUnbounded` |
| `kUnboundedOrInfeasible` | `kUnboundedOrInfeasible` |
| `kObjectiveCutoff` | `kObjectiveBound` |
| `kIterationLimit` | `kIterationLimit` |
| `kTimeLimit` | `kTimeLimit` |
| `kWorkLimit` | `kInterrupt` when the backend's own work stop fired |
| `kInterrupted` | `kInterrupt` (caller flag or chained callback), `kHighsInterrupt` |
| `kUnknown` | `kUnknown`, `kObjectiveTarget` |
| `kError` | `kLoadError`, `kModelError`, `kPresolveError`, `kSolveError`, `kPostsolveError`, `kMemoryLimit`, `kSolutionLimit` |

`kUnknown` means the solve finished without a clean certificate. The caller
decides from `basis_valid` and the infeasibility maxima, as
`HighsLpRelaxation::run` does today. `native_status` keeps the raw code. A
migrated `switch` that separates statuses this table merges
(`kModelEmpty`, `kObjectiveTarget`) must either prove the merged case
unreachable or switch on `native_status`.

### Conventions

The neutral conventions are HiGHS's public ones; every backend converts to
them.

| Topic | Contract |
|---|---|
| Infinity | `kLpInf` (= `kHighsInf`); input values with \|v\| ≥ `kLpInfiniteBound` are infinite |
| Row value | activity `a_i x` |
| Duals | `c - A^T y = d` in the model's sense |
| Row bounds | `[row_lower, row_upper]` |
| Row basis status | describes the activity: `kLower` = at `row_lower` |
| Column basis status | `kLower`/`kBasic`/`kUpper`/`kZero` |
| Basic header | variable index: `j` for column `j`, `num_col + i` for row `i` (HiGHS `getBasicVariablesArray`) |
| Logical column in `B` | `+e_i`. HEkk's logical carries bounds `[-upper, -lower]`, so its value is `-a_i x`. Callers use row activities, never logical values |
| Farkas ray | multipliers `w`: `(w^T A) x ≤ Σ w_i·(w_i>0 ? upper_i : lower_i)` has no solution in the column box. HiGHS: `w = -getDualRaySparse`, entry order kept |
| Basis payload | opaque `LpBasis` payload; HiGHS: none |

## Capability model and fallback rule

The core is required of every backend: load; incremental bound, cost and
coefficient edits; add/delete rows and columns; get/set basis; dual simplex;
the request limits; results; effort. Everything else is a bit in
`capabilities()`. Callers test `hasCapability()` before relying on one.

| Capability | When absent | Why this fallback |
|---|---|---|
| `kLpCapabilityFarkasRay` | **Refuse.** `getFarkasRay` gives `has_ray = false` and `kWarning`; the caller skips the proof (the node is still pruned) | A ray depends on the last pivot sequence, not on (model, basis); it cannot be rebuilt soundly |
| `kLpCapabilityTableau` | **HiGHS shadow** (stage 5 helper `LpHighsShadow`): load the model (read through the query methods into an `LpModel`) + `getBasis()` into a private `HighsLpBackend`, `setBasis` (factorises, no iterations), answer from it. The shadow lives for one epoch and is dropped on any edit, solve or basis change | Tableau rows are a pure function of (A, basis). Header and rows must come from the same object |
| `kLpCapabilityIterateSnapshot` | **Emulate** in the base class: save an `LpBasis`, restore with `setBasis` (same vertex, refactorised) | Correct; only performance and the trajectory change |
| `kLpCapabilityDualEdgeWeights` | `dualEdgeWeights()` returns `nullptr`; callers already handle that (`HighsTableauSeparator` falls back to fractionality order) | Scoring aid only |
| `kLpCapabilityPrimalStart` (stage 4b) | `setPrimalStart` returns `kWarning` and does nothing; the solve starts as it would | A start hint changes the path, never the result contract |
| `kLpCapabilityReduction` | `reduceModel` / `expandReduced` return `kError`; a composite that wanted to solve behind the reduction solves the LP as loaded, or leaves the request to the backend's own solver | A reduction is an optimisation of a cold solve, never part of its result contract |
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
- **Partly counted methods.** A backend may count only part of a
  method's work: a HiGHS barrier solve without crossover adds 0 (tested);
  a crossover's simplex clean-up adds its ticks, and a work limit stops it
  (tested bitwise against the raw tick clamp on gas11, stage 4b).
- **Other backends.** A backend with its own effort measure sets
  `nativeEffortPerUnit()` to its native effort per HEkk tick, fitted on
  matched LP solves.
- **Seconds.** The `det_effort.hpp` conversion from units to seconds stays
  with the consumers, on top of units.

## Termination hook

| Source | Neutral | HiGHS backend |
|---|---|---|
| Work | `work_limit`, `work_deadline` | One `kCallbackSimplexInterrupt` callback that the backend owns: `user_interrupt = cumulativeSyntheticTick() > stop`. This is today's clamp predicate, so the stop iteration is the same |
| Wall | `time_limit` | `setOptionValue("time_limit", max(getRunTime() + limit, 0))`, restored afterwards |
| External | `interrupt` (`const std::atomic<bool>*`) | polled in the same callback; `kCallbackIpmInterrupt` started too when a flag or a callback chain is set (the work stop is simplex-only) |
| HiGHS-only chain | `HighsLpBackend::setCallbackChain` | called after the backend's checks with the original arguments. Root racing chains here instead of calling `Highs::setCallback` |

The backend owns the `Highs` callback slot. Nobody else may call
`setCallback` on a wrapped `Highs`.

## Threads

`LpSettings::threads` is applied at solve time, because an instance can be
built on one thread and solved on another.

| Policy | HiGHS |
|---|---|
| `kInherit` | touch nothing (the node LP keeps its configured options) |
| `kSerial` | `threads = auxiliarySolveThreads()` (`beers/mip/HighsAuxiliarySolve.h`), `parallel = off`: the former `runAuxiliary`, deleted in stage 4a |
| `kFixed` | `threads = num_threads`. Invalid on a scheduler thread of another size |

A backend that cannot see the fork's scheduler must not read `kInherit` as
its automatic thread count: an LP owner on a `-j N` worker (the node LP)
then runs one thread per worker. An owner that wants more threads names
them with `kFixed`.

`hgs_optimize`'s conditional swap-and-restore has the same effect as
`kSerial` for every serial auxiliary model: the solve is serial on the
calling thread. Since stage 4b the bilevel auxiliary LPs choose with
`aux_lp_threads` (`kSerial` for one thread, `kFixed` otherwise: a setup LP on
the main thread may create that thread's scheduler and must create it at the
run's size; [Stage 4b](#stage-4b-bilevel-auxiliary-lps-on-the-interface),
decision 1). `kFixed` with `num_threads = 0` is the backend's automatic
count.

## Backend-specific set-up and raw access

The base class has no escape hatch. Backend-specific code checks `kind()`
and casts to the concrete class: `HighsLpBackend::from(solver)` returns the
adapter or `nullptr` for any other backend.

| Mechanism | Purpose | Rule |
|---|---|---|
| Hints (`LpSolveRequest::hints`) | Neutral performance hints. `kLpHintBilevelPairTree`, `kLpHintBilevelRoot`, `kLpHintComplProbe`, `kLpHintBilevelCleanup`, `kLpHintFaceLp`, `kLpHintMipTree`, `kLpHintTrial`, `kLpHintDive`, `kLpHintColdStart` (a first solve without a basis) and `kLpHintAuxiliary` (a persistent auxiliary LP of a primal heuristic or of the model build) mark the solve classes a backend may route to a specialised solver ([below](#node-engine-composite)); the HiGHS backend reads no hint | Never change the result contract; unknown hints are ignored |
| Hinted-route surface | `LpSolveResult::route`, `routesHints`, `saveIterateForHints`, `hintedIterateSaved`, `leaveHintedRoute`, `deferDualExport`, the start calls, `retainedBytes` ([below](#node-engine-composite)) | Neutral, with defaults for backends without a route; never a downcast |
| HiGHS set-up on `HighsLpBackend` | `HighsLpBackendConfig` (entry `kRun`/`kOptimizeLp`, options, profiling, barrier solver string), `setEntry`, `setBarrierSolver`, `passHighsOptions`, `setHighsOptionValue` (one HiGHS option; `infinite_bound` refused), `setProfiling`, `initializeSingleThreadedProfiling`, `setCallbackChain`, `setWorkAccounting` (`HighsLpWork`: ticks, auxiliary or PADM block clock), `loadHighsLp`; the static load helper `loadHighsLpInto` (stage 4a: `loadHighsLp` on this adapter, `fromHighsLp` + `loadModel` on any other backend); the static conversions (`fromHighsLp`, `toHighsLp`, `fromHighsBasis`, `toHighsBasis`) | May stay permanently. Used at set-up time, or as a performance-only option toggled around a single solve (stage 4b: the dual-vertex search's `simplex_scale_strategy` for its presolved dual start), restored afterwards. Must never change what a solve means. The `setOptionValue` writes that apply request fields or settings are *implementation*, not API |
| Raw solver `HighsLpBackend::highs()` | The underlying `Highs` | Allowed only for (a) out-of-scope features (M9; M8 until the [neutral race](#root-race-on-the-interface)) and (b) not-yet-migrated code during stages 2-4. Each cast that leads to it carries `LPIFACE-HATCH(<site id>): <reason>`, handles a `nullptr` from `from()`, and reports mutations with `notifyExternalChange()`. The tagged-cast count is tracked per stage and must fall: a newly migrated feature with a neutral meaning gets a neutral form (as the primal start did in stage 4b), never a new hatch. Since stage 4b the count was 1 (M8); since the [neutral root race](#root-race-on-the-interface) it is 0 |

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
  (for example a copied HEkk engine). It drops that state at
  structure, basis or option changes. `notifyExternalChange` is how code
  that used the raw solver reports those changes.

## Call mapping

| Interface | HiGHS (`HighsLpBackend`) |
|---|---|
| construct / `clone` | `Highs`; `output_flag=false`, `passOptions`, `passModel`, `setBasis` |
| `configure` | `setOptionValue` (tolerances, `random_seed`, `output_flag`, `presolve`, `solver`/`simplex_strategy`, `simplex_iteration_limit`, `parallel` on/off; `LpThreads::kSerial` sets `parallel = off` at each solve regardless) |
| `loadModel` | `toHighsLp` + `passModel(HighsLp)` |
| model queries | `getLp()` fields; `getColumn` / `getRow` from the stored matrix in either orientation |
| `changeObjectiveSense` / `Offset` | `changeObjectiveSense` / `changeObjectiveOffset` |
| `changeColCosts[Range]` | `changeColsCost(set)` / `(from,to)` |
| `changeColBounds[Range]` | `changeColsBounds(set)` / `(from,to)` |
| `changeRowBounds[Range]` | `changeRowsBounds(set)` / `(from,to)` |
| `changeCoefficient` | `changeCoeff` |
| `addRows` / `addCols` | `addRows` / `addCols` |
| `deleteRowsRange` / `Mask` | `deleteRows(from,to)` / `deleteRows(mask)` |
| `deleteColsRange` / `Mask` | `deleteCols(from,to)` / `deleteCols(mask)` |
| `getBasis` / `setBasis` | `getBasis` / `setBasis` with `alien = !exact`; statuses only, no payload |
| `basisValid` | `getBasis().valid` |
| `clearSolverState`, `kCold` | `clearSolver` |
| `solve` | `run` or `optimizeLp` per `HighsLpEntry` |
| limits | `setOptionValue` of `time_limit`, `objective_bound`, `simplex_iteration_limit`, `ipm_iteration_limit`; callback |
| status, objective | `getModelStatus`, `getInfo()` |
| infeasibility maxima | `info.max_primal/dual_infeasibility` |
| iterations | `info.simplex/ipm/crossover_iteration_count` |
| vectors | `getSolution()` fields |
| `effort` | `cumulativeSyntheticTick()` / 1.0 |
| `getFarkasRay` | `getDualRaySparse`, negated |
| `hasFactorization` | `hasInvert` |
| `basicHeader` | `getBasicVariablesArray` |
| `basisInverseRow` | `getBasisInverseRowSparse` |
| `tableauRow` / `tableauColumn` | `getReducedRow` / `getReducedColumn` |
| `dualEdgeWeights` | `getDualEdgeWeights` |
| `setPrimalStart` | `setSolution` (column values only; `basisForSolution` crashes the next solve's basis) |
| `saveIterate` / `restoreIterate` | `putIterate` / `getIterate` |
| concrete-class access | `HighsLpBackend::from()`, `highs()` |

## Selection

`createLpSolver(engine)` returns a fresh, empty instance of the HiGHS
backend, wrapped in the node-engine composite for `LpNodeEngine::kBeersLp`;
`createLpSolver()` takes `defaultLpNodeEngine()`. There is one standard
backend, so nothing selects it: every site, including the per-site
exceptions listed in [Stage 5b](#stage-5b-one-factory-for-every-site),
builds on it. The only choice is the
node engine is a separate choice (the option `bilevel_simplex_solver`,
[Node engine composite](#node-engine-composite)).

## Stage plan

| Stage | Content | Validation |
|---|---|---|
| 0 | This note and the headers | Headers compile at `-std=c++11` and `-std=c++17` with `-fsyntax-only`; links checked |
| 1 | `.cpp` bodies, HiGHS backend, unit tests, build registration. **No call site changes** | Unit tests (brief below); full `ctest`. A diff check proves nothing outside the new files and build lists changed, so behaviour is bitwise neutral by construction |
| 2 (done: [Stage 2](#stage-2-node-lp-on-the-interface)) | `HighsLpRelaxation` holds `std::unique_ptr<LpSolverInterface>` (M1, M2, M5, M6). Close the 105 `getLpSolver()` leaks with neutral accessors on the relaxation (bounds, costs, basis, solution reads, effort, tableau). Move the frozen-randvec guard into the backend. M8/M9 use the raw solver through a tagged cast. Sites keep their `HighsLp`: they load it with `HighsLpBackend::loadHighsLp` (no copy) or convert with `fromHighsLp`; any `HighsLp`-building helper lives in the adapter or a separate adapter file, never in the neutral layer. Code that reads `getLp()` today switches to the query methods | **Bitwise neutral.** Full CI suite. Node-LP replay digests identical, where the trace tooling (#14) has landed. Default-behaviour control (the eight-instance set used for PR #23, including a `mip-lp` case): identical status, primal/dual bounds, nodes, LP iterations and ticks, at `-j 1` and `-j 2`. Plain-HiGHS `unit_tests` (shared layer). Any difference is a routing bug, not noise |
| 3 (done: [Stage 3](#stage-3-λ-cleanup-lp-on-the-interface)) | λ-cleanup LP (M11) | Bitwise neutral on cleanup-active instances at `-j 1` and `-j 2` (the threads policy replaces `runAuxiliary`); `beers_*` suite; a gate-fired check that the cleanup ran |
| 4a (done: [Stage 4a](#stage-4a-repair-and-sd-root-lps-on-the-interface)) | The remaining MIP-layer auxiliary LPs: repair LP (M10), SD root probe (M12) and EF (M13); `runAuxiliary` deleted | Bitwise neutral where they fire at `-j 1`; at `-j 2` where the baseline reproduces itself; `[lp_iface]` pattern tests |
| 4b (done: [Stage 4b](#stage-4b-bilevel-auxiliary-lps-on-the-interface); B17-B19 exist only on the packing branches) | Bilevel auxiliary LPs (B2-B14, B17-B19). Port `hgs_aux_lp` / `hgs_optimize` into an `LpSettings` preset; delete the per-site clamp, time-limit and thread code | Per helper: bitwise neutral on an instance where it fires (`--require` its log line); `beers_*` suite; `mip-lp` A/B. B12's hand pivot also needs a tableau-column regression |
| 5 (done: [Conformance](#conformance-and-contract-details), [Stage 5b](#stage-5b-one-factory-for-every-site)) | Conformance tests that run over every available backend, in a runtime loop; the contract details they settled. `lp_backend` option and `--lp-backend`; every site reads the backend from the options it serves | Conformance cases green; the default `-j 1` control identical to the previous head |

## Stage 1 implementation brief

### Files to create

| File | Content |
|---|---|
| `beers/lp_iface/LpSolverTypes.cpp` | `LpBasis::clear`; `LpSparseVector::setup` (resize `array` to `dim`, zero-filled; `index` to `dim`; `count = 0`) and `clear` (zero `array[index[k]]` for `k < count`, `count = 0`); `lpStatusToString`; `lpBackendName` / `lpBackendFromString` (`"default"`) |
| `beers/lp_iface/LpSolverInterface.cpp` | Constructor and destructor. `solve()`: `stop = min(work_limit < inf ? effort_native_now + work_limit * perUnit : inf, work_deadline < inf ? work_deadline * perUnit : inf)`; `before = nativeEffort()`; `solveNative`; `result.work = (nativeEffort() - before) / perUnit`; store `last_result_`. Default optional methods refuse (`kWarning`, `has_ray = false`, `nullptr`, `false`). Emulated `saveIterate` / `restoreIterate` via `getBasis` / `setBasis`; `dropEmulatedIterate`. Default `notifyExternalChange` drops the emulated iterate on `kLpExternalChangeStructure`. `lpBackendAvailable`, `defaultLpBackend`, `createLpSolver` (`kDefault`: `new HighsLpBackend()`; any other kind: `nullptr` plus an error string) live in `LpSolverFactory.cpp` |
| `beers/lp_iface/HighsLpBackend.cpp` | See the forwarding table; also `statusFromHighs` per the status table (`kInterrupt` → `kInterrupted`), the type conversions and the layout `static_assert`s |
| `beers/check/TestLpSolverInterface.cpp` | Catch tests tagged `[lp_iface]` |

`effort_native_now` must be read inside `solve()` immediately before
`solveNative`, so a relative limit means "from this solve's start".

Do not add `std::make_unique`, generic lambdas or any C++14 feature: these
translation units compile at C++11.

### Registration

| File | Change |
|---|---|
| `cmake/sources.cmake` | add the four `.cpp` files (with `LpSolverFactory.cpp`) to `highs_sources` and the three `.h` files to `highs_headers` |
| `check/CMakeLists.txt` | add `TestLpSolverInterface.cpp` to `TEST_SOURCES` (CMake only, like `TestAuxiliarySolve.cpp`) |

### HiGHS backend forwarding

| Method | Behaviour |
|---|---|
| constructor | if `silent`: `setOptionValue("output_flag", false)`; then `passOptions(*options)` if non-null; then `setProfiling(profiling)` if non-null (the order of the relaxation copy constructor) |
| `capabilities` | every bit |
| `clone` | new backend with the same `config_` (`options = nullptr`), then exactly `setOptionValue("output_flag", false)`, `passOptions(highs_.getOptions())`, `passModel(highs_.getLp())`, `setBasis(highs_.getBasis())`, unconditionally and in this order. Copy `settings_`; do **not** copy the callback chain |
| `configure` | store `settings_`; for each field that is not "leave alone", `setOptionValue`. `kDualSimplex` sets `solver = simplex` and `simplex_strategy = kSimplexStrategyDual`; `kPrimalSimplex` the same with `kSimplexStrategyPrimal`; `kBarrier` sets `solver = config_.barrier_solver`; `kFirstOrder` sets `solver = pdlp` |
| `loadModel` | refuse an inconsistent `LpModel` (`kError`, model untouched); otherwise `toHighsLp` (copy, or move for the rvalue) and `passModel`; `dropEmulatedIterate()`. `loadHighsLp` refuses a non-continuous integrality, otherwise `passModel(lp)` / `passModel(std::move(lp))` |
| edits | one-to-one per the call-mapping table, return status passed through. Structural edits (`add*`, `delete*`, `changeCoefficient`) call `dropEmulatedIterate()` |
| `getBasis` | `fromHighsBasis(highs_.getBasis(), basis)`: `valid`; `exact = !alien`; statuses by cast; no payload (`payload_backend = kNone`, `payload_values` empty, `payload_tags` = {-1, -1}) |
| `setBasis` | `toHighsBasis` into a `HighsBasis` (`alien = !exact`; any payload dropped), then `highs_.setBasis(hb)` |
| `basisValid` / `clearSolverState` | `getBasis().valid` / `clearSolver()` |
| `solveNative` | (Method-limit refusals happen earlier, in the base `solve()`.) 1. **Refuse**: finite cutoff on a maximisation model, or a method/crossover without its capability: `kError`, no side effect. 2. **Apply** (`applyRequest`, inside an RAII scope): for each non-default field, save the old option value and set the new one with `setOptionValue` (`time_limit` = `max(getRunTime() + limit, 0)`, `objective_bound`, `simplex_iteration_limit`, `ipm_iteration_limit`, `presolve`, `run_crossover`, `solver`, and `simplex_strategy` only when it differs); a failed write makes the apply fail. Thread policy: `kSerial` as `runAuxiliary`, `kFixed` sets `threads`; neither is restored. An apply failure returns `kError` here. 3. **Clear**: if `kCold`, `clearSolver()`. 4. **Arm** (`armCallback`): install the one callback lazily; `startCallback(kCallbackSimplexInterrupt)` when a work stop, flag or chain is set, plus `kCallbackIpmInterrupt` when a flag or chain is set. 5. **Run**: start the steady clock; call `run()` or `optimizeLp()` per `HighsLpEntry`. 6. **fillResult** (below; a failed call reports `kError`, -1 iterations). 7. **Restore** on every exit, exceptions included (the RAII scope): stop the callbacks, restore the overrides, drop the interrupt and work-stop pointers |
| callback body | `fired = cumulativeSyntheticTick() > work_stop_`; `flag = interrupt_ && interrupt_->load(std::memory_order_relaxed)`; `user_interrupt = fired \|\| flag`; record which one fired; then `chain_` if set. Its `user_interrupt` is OR-ed in and counts as `kInterrupted` |
| `fillResult` | status = `statusFromHighs(getModelStatus())`, with `kInterrupt` → `kWorkLimit` if the work stop fired; `native_status`; `objective = info.objective_function_value`; primal/dual status from `info.primal/dual_solution_status`; `basis_valid = info.basis_validity == kBasisValidityValid`; infeasibility maxima; the three iteration counts; seconds |
| vectors, objective | `getSolution()` fields; `getInfo().objective_function_value` |
| `getFarkasRay` | `getDualRaySparse(has, scratch_)` (`scratch_` set up to `num_row`); copy `index[k]` in order, `array[i] = -scratch_.array[i]` |
| tableau | `hasInvert`; `getBasicVariablesArray`; `getBasisInverseRowSparse` → copy in order; `getReducedRow(position, row.array.data(), &row.count, row.index.data(), binv ? binv->array.data() : nullptr)`; `getReducedColumn` likewise |
| weights, iterate | `getDualEdgeWeights`; `putIterate` / `getIterate` |
| `notifyExternalChange` | base behaviour (the `Highs` holds all state) |

### Unit tests (`beers/check/TestLpSolverInterface.cpp`, `[lp_iface]`)

Fixtures: the 2×1 LP from `TestAuxiliarySolve.cpp`; `avgas` (`check/Avgas.h`);
an infeasible LP; an unbounded LP; an LP with ranged, equality and free rows;
`check/instances/adlittle.mps` (enough iterations for limits).

| Test | Asserts |
|---|---|
| `LpIfaceStatusMap` | every `HighsModelStatus` from `kMin` to `kMax` maps through `HighsLpBackend::statusFromHighs` as in the table; names are distinct |
| `LpIfaceSelection` | name round trip; unknown name rejected; `kDefault` available, `kNone` and `kBeersLp` not; `createLpSolver(kNone) == nullptr` with an error; `kind()`; `HighsLpBackend::from()` finds the adapter and maps `nullptr` to `nullptr` |
| `LpIfaceForwardingBitwise` | the same scripted sequence (load, solve, set and range bound edits, cost edits, `addRows`, `deleteRowsMask`, warm re-solve, cold solve, basis round trip) on a raw `Highs` and on `HighsLpBackend`, for each fixture, both entries and three load paths (`LpModel` rvalue, `LpModel` lvalue, `loadHighsLp`): the model queries equal the raw `getLp()`, and `==` on statuses, objective, all four vectors, iteration counts, basis statuses, and `effort() == cumulativeSyntheticTick()` |
| `LpIfaceRequestRestores` | after a solve with every override set, every touched option equals its pre-solve value |
| `LpIfaceLimits` | `iteration_limit = 1` → `kIterationLimit`. A cutoff below the optimum → `kObjectiveCutoff`. A finite cutoff on a maximisation model → `kError` with effort unchanged |
| `LpIfaceWorkClamp` | `work_limit` tiny → `kWorkLimit`; the iterations and ticks equal a raw `Highs` with today's clamp lambda at `stop = ticks_before + limit`; `work_deadline` gives the same result |
| `LpIfaceInterrupt` | a preset flag → `kInterrupted`, not `kWorkLimit`; a chained callback is invoked, and its interrupt → `kInterrupted` |
| `LpIfaceEffort` | `effort()` is monotone across `loadModel` / `clearSolverState`; `result.work` equals the delta |
| `LpIfaceFarkas` | on the infeasible LP, `has_ray`; multipliers are the exact negation of the raw ray, in the same order; the proof inequality is violated over the column box |
| `LpIfaceTableau` | `basicHeader` matches `getBasicVariables` after translation; `tableauColumn` of each basic structural is the unit vector at its position; `tableauRow` is bitwise equal to raw `getReducedRow` |
| `LpIfaceBasisRoundTrip` | get → set → get keeps the statuses, with no payload (`kNone`); the warm re-solve takes 0 iterations; an incomplete basis with `exact = false` is repaired like an alien basis |
| `LpIfaceIterate` | save, edit, solve, restore, solve matches the raw `putIterate` / `getIterate` sequence bitwise. A test-only subclass that masks the capability exercises the base emulation (optimum regained) |
| `LpIfaceClone` | the clone solves bitwise like the raw copy recipe; its effort starts at 0 |
| `LpIfaceThreads` | `kSerial` solves on a fresh `std::thread` and on a `-j 2` scheduler worker (pattern from `TestAuxiliarySolve.cpp`) |
| `LpIfaceRefusals` | integer column → `kError` from `loadHighsLp` and `fromHighsLp`; inconsistent `LpModel` → `kError`, model untouched; the base default optional methods refuse as specified (test-only subclass calling `LpSolverInterface::` versions) |

### Validation commands

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BEERS=ON -DBUILD_TESTING=ON -DALL_TESTS=ON
cmake --build build -j 3
./build/bin/unit_tests "[lp_iface]"   # unit_tests exists only with ALL_TESTS=ON (FAST_BUILD is the default)
# each case alone too: a case must not depend on state an earlier case left
for t in $(./build/bin/unit_tests "[lp_iface]" --list-test-names-only | grep LpIface); do
  ./build/bin/unit_tests "$t" || echo "FAILED: $t"; done
grep -nE 'Highs|HEkk|Ekk|kHighs|HighsInt' beers/lp_iface/LpSolverTypes.* \
  beers/lp_iface/LpSolverInterface.*   # must print nothing
ctest --test-dir build --output-on-failure
ctest --test-dir build -R beers --output-on-failure --no-tests=error
git diff --stat origin/bilevel -- . ':!beers/lp_iface' ':!beers/check/TestLpSolverInterface.cpp' \
  ':!cmake/sources.cmake' ':!check/CMakeLists.txt' \
  ':!beers/docs' ':!beers/README.md'   # must be empty
```

Also confirm that no existing translation unit references the new symbols,
for example by grepping `lp_iface/` includes outside the new files and the
test.

### Must not change in stage 1

No existing `.h` or `.cpp` outside `beers/lp_iface/`; no call site; no
`Highs.h` edit; no `HighsOptions` entry; no environment variable; no
`solver_options.md` row (there is no knob); no change to the bilevel tree
beyond docs. The commit subject is `lp: implement HiGHS LP backend` (one
commit, or two if the tests are split off).

### Stage 1 deviations

What the implementation does differently from the brief above, and why.

| Brief | Implementation | Reason |
|---|---|---|
| `solveNative`: 1. `kCold` clear, 2. refusals, 3. apply | Refuse, apply, then the `kCold` clear | A refused request, or one whose options fail to apply, then leaves the basis alone |
| Callback started for a work stop, flag or chain; stopped "when none is" at the next solve | Started as specified, plus `kCallbackIpmInterrupt` when a flag or a chain is set (as the termination-hook table says); both stopped after every solve | No stale callback stays active for a raw `run()` between interface solves; a chain also sees barrier solves |
| `kInterrupt` → `kWorkLimit` "if the work stop fired" | `kWorkLimit` only if the work stop fired and neither the flag nor the chain interrupted | A preset flag with an exhausted work limit reports `kInterrupted` (tested) |
| `tableauColumn` via `getReducedColumn(..., &count, index)` | `getReducedColumn(col, array, nullptr, nullptr)`, then the nonzeros listed in position order | Upstream bug: `Highs::basisSolveInterface`'s dense-result branch with an index buffer assigns `solution_num_nz = 0` (the pointer) and then dereferences it. The array is bitwise the raw dense result; the index order is position order, not HVector order. **Superseded in stage 4b** (decision 4): the indexed call, HVector order; the branch is unreachable after `HFactor::ftranCall`'s `reIndex()` |
| `kOptimizeLp` entry needs nothing extra | Requires a profiling target (`HighsLpBackendConfig::profiling`, `setProfiling`, or `initializeSingleThreadedProfiling` on `highs()`) and a task scheduler on the calling thread | `Highs::optimizeLp` sets up neither (`run()` does both): `returnFromSolveLpSimplex` dereferences the profiling target and `HEkk::chooseSimplexStrategyThreads` the scheduler, so a raw `Highs` segfaults the same way. MIP-owned LPs have both. The tests give each instance its own target and call `highs::parallel::initialize_scheduler()` |
| HIGHSINT64 build of the tests | The library cannot be built with `HIGHSINT64`: `beers/data/highs_model_ops.h` static_asserts `HighsInt == int` (pre-existing, outside stage 1). `HighsLpBackend::forceIndexConversionForTesting()` runs the conversion branches in a default build instead; the forwarding and tableau tests run both ways. The backend and test sources also pass `-DHIGHSINT64` syntax checks | The conversion code must not stay unexecuted |
| `tableauRow` reset `count` only | Clears the output first | A failed call left stale nonzeros behind a zero count |
| `toHighsBasis`: `alien = !exact` | Also `was_alien = !exact`; debug fields keep their defaults | `was_alien` only feeds a debug assertion in `HEkk::setBasis`; an exact basis read after a solve has `was_alien = false` |
| `HighsLpBackendConfig::options` kept | Used in the constructor, then reset to `nullptr` | The backend must not hold a pointer its owner may free; `clone()` passes `nullptr` anyway |
| Neutral API uses `HighsLp`, `HighsInt`, `HighsStatus`, `ObjSense`, `kHighsInf`; `model()` returns `const HighsLp&`; hatches `highsBackendOrNull()` / `highsOrNull()` on the base; `lpStatusFromHighs` in `LpSolverTypes` | Neutral types only (`LpModel`, `LpIndex`, `LpCount`, `LpReturn`, `LpSense`, `kLpInf`, `kLpCountInf`); model query methods; no hatch on the base (cast through `HighsLpBackend::from`); the status map is `HighsLpBackend::statusFromHighs`; selection moved to `LpSolverFactory.cpp` | Owner decision during stage 1: the neutral layer is the fork's own code and must not point at HiGHS. Supersedes the stage 0 "Vocabulary" rule |
| `HighsLpBackend.cpp` helpers in an anonymous namespace | A named namespace (`lp_iface_highs`), every call qualified (no using-directive) | The library is a unity build, where an anonymous namespace is shared with neighbouring files |

Contract points the implementation made explicit:

- **The cutoff is advisory.** A backend MAY stop with `kObjectiveCutoff`
  once its dual bound passes `objective_cutoff`; it may also finish with
  another status. HiGHS applies `objective_bound` in dual simplex phase 2
  of the LP it solves, and sets it to infinity while it solves a presolved
  LP (`Highs.cpp`, "Don't try dual cut-off when solving the presolved
  LP"). Cold `adlittle` with a cutoff below the optimum: presolve off stops
  with `kObjectiveCutoff`, presolve on runs to `kOptimal`. `LpIfaceLimits`
  asserts both.
- **A ray may be absent after `kInfeasible`.** When presolve proves
  infeasibility no simplex solve runs and no dual ray is recorded:
  `getFarkasRay` gives `has_ray = false` with `kOk`. `LpIfaceFarkas` solves
  the infeasible fixture cold both ways: presolve off gives a ray (checked
  against the raw ray and as a proof), presolve on gives none, in raw
  HiGHS too.

Test notes:

- The base-class defaults in `LpIfaceRefusals` are called by qualified name
  (`be.LpSolverInterface::getFarkasRay(...)`). One test-only subclass
  (`ProfiledBackend`) masks capabilities for the emulated iterate and for
  the method refusal.

## Stage 2: node LP on the interface

`HighsLpRelaxation` owns its LP as `std::unique_ptr<LpSolverInterface>`,
made by `createLpSolver()`. Every MIP-layer caller reaches
that LP through relaxation accessors; `getLpSolver()` is gone. The copies
built from a relaxation (M2 dive LPs, M5 CLNS, M6 probe LPs and their
parallel workers, the per-worker tree LPs) are `clone()`s. The fresh LPs of
M3 (rounding heuristics) and M4 (HighsSearch's last-resort re-evaluation)
are new relaxations. Swapping in another backend needs no MIP-layer change
except the root race (M8), which refuses itself when `from()` returns
`nullptr`. The stage is a pure refactor: no flag, environment knob or
default changed, so `solver_options.md` is untouched.

### Mapping

The Before column records the stage 1 code. Its `setTimeLimitFast`,
`setObjectiveBoundFast` and `setSolverFast` were fork setters that were
removed with the fork's simplex tuning; the backend now writes those
options with `setOptionValue`.

| Before (raw `Highs`) | Now |
|---|---|
| `Highs lpsolver` + `applyRelaxationSolverOptions` | factory instance. The neutral part of the block -- log output off, `random_seed`, the primal and dual feasibility tolerances (`mip_feasibility_tolerance` and a tenth of it) -- is `relaxationSettings()`, applied with `configure()` on every backend. The HiGHS-only part goes through `HighsLpBackend::from()` at construction (`applyRelaxationTuning`, which forwards the MIP's `simplex_dual_edge_weight_strategy`, `dual_simplex_cost_perturbation_multiplier`, `simplex_price_strategy`, `simplex_update_limit` and `simplex_scale_strategy` with `setHighsOptionValue`), with the `kOptimizeLp` entry and the barrier solver `mip_lp_solver` names. HiGHS ends up with the same option values |
| copy constructor recipe | `clone()` (the same recipe, unconditional); the relaxation copies its sticky request state, not the callback (a copied `Highs` had none either) |
| `passModel(HighsLp)` in `loadModel` | `HighsLpBackend::loadHighsLp` (no copy); `fromHighsLp` + `loadModel` on other backends |
| `setTimeLimitFast(max(getRunTime() + left, 0))` per `run()` | `LpSolveRequest::time_limit = max(left, 0)` per solve; the backend sets `max(getRunTime() + limit, 0)` |
| `setObjectiveBoundFast` (sticky) | `objective_cutoff` of every request (relaxation member) |
| `simplex_iteration_limit` (sticky) | `LpSettings::iteration_limit` via `configure()` |
| `presolve`, `output_flag` (sticky) | `LpSettings::presolve` / `output` via `configure()` |
| `simplex_strategy` (pump, M4, recovery) | `LpSettings::method` (sticky) and the variant in every simplex request; the cold zero-cost root primal is per request |
| `setSolverFast(simplex/ipx/hipo)` per solve | the request's method (`kDualSimplex` / `kPrimalSimplex` / `kBarrier`) |
| `optimizeLp` | `solve()` |
| CLNS tick clamp (`setCallback` + `stop_tick`) | `setWorkDeadline()`: `work_deadline` of every simplex request (`kWorkLimit`) |
| `parallel = off` after the root | `setSerialNodeLps()`: `LpSettings::parallel = kOff` via `configure()` |
| pump's `primal_simplex_bound_perturbation_multiplier = 0` | `disablePrimalBoundPerturbation()`: HiGHS-only, path and performance only |
| `cumulativeSyntheticTick()` | `effort()` (one unit is one tick, exactly) |
| `getInfo()`, `getModelStatus()` read later | `currentSolveState()` (live; edits invalidate it as before) |
| `getLp()` arrays | `getModelView()` / `getMatrixView()` (zero-copy views) |
| `getLp()` copies (sub-MIP, restart) | `exportLp()`: `getModel()` + `toHighsLp`, plus the names, model name and `bilevel_` residue loadModel passed |
| `getSolution()` | a `Solution` view of the backend's vectors; in-place edits through `mutableColValues` / `mutableColDuals` |
| `getBasis().col_status[j]` | `colBasisStatus(j)` / `rowBasisStatus(i)` |
| `getBasicVariablesArray`, `getBasisInverseRowSparse`, `getDualRaySparse`, `getDualEdgeWeights` | `basicHeader`, `basisInverseRow`, `getFarkasRay` (negated: the proof uses the multipliers directly), `dualEdgeWeights` |
| `getBasisInverseRow` + `getReducedRow` (dense, compl cuts) | `basisInverseRowDense` + `tableauRowDense` |
| `putIterate` / `getIterate` (strong branching) | `saveIterate` / `restoreIterate` |

### Decisions

1. **Model reads: zero-copy views, not query copies, not a mirror.** The
   node LP reads its bounds per integral column in every `resolveLp`, every
   row's bounds and every column of A in each dual proof, and A again in
   the separators and the complementarity cuts. The stage 1 query methods
   copy: a range `getColBounds` per re-solve is O(n) per node, and `getRow`
   on HiGHS's column-wise matrix is O(nnz) per row. A relaxation-maintained
   mirror, updated from the relaxation's own edits, cannot stay exact:
   HiGHS normalises |v| >= 1e20 on input and rewrites bounds inside a solve
   (`calledOptimizeModel` -> `infeasibleBoundsOk` fixes bounds that cross by
   less than the primal feasibility tolerance). So the interface gained
   read-only views of the backend's own arrays (`*Data`,
   `colwiseMatrixData`), valid until the next mutating call. Per node LP
   re-solve the relaxation now takes one `ModelView` (7 virtual calls),
   one `MatrixView` (1) and one `Solution` view (6), and copies nothing;
   before, the same reads were direct references into `Highs`. Basis
   statuses are read one at a time (one virtual call each; no basis
   copy). `getModel()` (one O(nnz) copy) serves only the cold full copies:
   the sub-MIP models, the restart model and M7's IPM LP, which copied the
   `HighsLp` before as well. A backend without native arrays keeps caches
   behind the views.
2. **Live state next to the snapshot.** Code outside `run()` read
   `getInfo()` / `getModelStatus()` after edits, when HiGHS had already
   invalidated them (an aged-out cut then skips aging, a probe re-solves).
   `currentSolveState()` reports the backend's live state, so those reads
   keep their meaning; `lastResult()` stays the snapshot.
3. **Node bases are `LpBasis` (open question 1).** Measured on the control
   set (instrumented build): 0.45-1.3 stores and 0.4-0.7 installs per node
   on the bilevel instances (2AP05-1: 8,938 and 9,694 over 19,446 nodes;
   enigma: 17,559 and 17,982 over 35,866). Conversions per operation:

   | Storage | Store | Install |
   |---|---|---|
   | `HighsBasis` before stage 2 | 1 copy | `Highs::setBasis` copy only |
   | `HighsBasis` across the interface (commit 49a63d8005) | 2 conversions, 2 allocations | 2 conversions + `Highs::setBasis` copy, 2 allocations |
   | `LpBasis` (now) | 1 conversion (the old copy) | 1 conversion into the backend's reused scratch + `Highs::setBasis` copy, no allocation |

   Micro-measurement (Mac, one run each, for scale only; these LPs carried
   no DSE payload): store 0.16-0.37 us as `LpBasis` against 0.16-0.29 us
   for the `HighsBasis` copy, install 0.26-1.22 us against 0.23-1.07 us,
   while the warm re-solve that follows an install took 0.56-1.08 ms
   (25fv47, 80bau3b, greenbea). The extra install copy is O(n + m) bytes
   (plus 8 bytes per variable when DSE weights ride along). That is no
   measurable cost, and the `LpBasis` form leaves no HiGHS type at the LP
   boundary. `firstrootbasis`, the SD probe basis and the sub-MIP root
   basis stay `HighsBasis`: the restart and presolve code edit them in
   HiGHS's index space. The relaxation converts them where they meet the
   LP, through the adapter's static conversions, which also work for any
   other backend (a `kDefault` payload is ignored there).
4. **M7 runs through the interface (open question 2).** The
   iteration-limit recovery is an ordinary barrier solve of the same LP:
   a second instance from the same factory, `LpSettings::method =
   kBarrier`, root-only presolve as `kOff` (else the backend default,
   HiGHS's "choose"), the node LP's iteration count as the sticky simplex
   limit, `ipm_iteration_limit = 200` per request, the model by
   `getModel()`, and the basis back as an `LpBasis`. Only the choice
   between HiPO and IPX (and the HiPO-to-IPX retry) is HiGHS set-up
   (`setBarrierSolver`). Keeping it on the hatch would have left raw `Highs`
   use in the node LP's main path for a feature that has a neutral
   meaning. Validated bitwise (below) on a temporary build that forces the
   node iteration limit to 5 in both arms: 2-82 recoveries per run.
5. *(Record of removed code.)* This decision moved the frozen-randvec
   guard into the HiGHS backend. The guard, its option
   `simplex_freeze_random_vectors` and `sampleNodeResolveIterations` were
   removed with the fork's simplex tuning
   ([untuned_lp_side.md](untuned_lp_side.md)).
6. **Solve-affecting options follow the solve.** Every relaxation solve,
   including `removeCuts`'s re-solve outside `run()`, now names its method
   and carries the time limit, cutoff and deadline. The options a HiGHS
   solve sees are the ones it saw before; between solves the backend holds
   its configured values instead of the last solve's. A HiGHS simplex
   request writes `simplex_strategy` only when it differs (setOptionValue
   scans option names). `HighsLpBackend::setBasis` reuses one scratch
   `HighsBasis`.

### Views and caches on other backends

The views (`colCostData`, `colLowerData`, `colUpperData`, `rowLowerData`,
`rowUpperData`, `colwiseMatrixData`) are zero-copy on HiGHS because they
are `Highs`'s own arrays. A backend without native arrays serves
them from caches it owns. The contract every backend keeps:

| Topic | Rule |
|---|---|
| Availability | All six are required core: the node LP reads bounds, costs and A only through them and has no fallback. `colwiseMatrixData` returns false only on a backend failure (HiGHS serves a converted copy should its matrix ever be row-wise). |
| Lifetime | A pointer is valid until the next mutating call on the same instance: any edit, `addRows`/`addCols`/`delete*`, `loadModel`, `setBasis`, `clearSolverState`, `configure`, `restoreIterate`, and `solve()`. A solve counts because HiGHS may rewrite bounds in it (`infeasibleBoundsOk`) and a backend may refresh its caches there. Callers re-read after any of these (the relaxation takes its views per use and never across an edit). |
| Content | The model as the backend holds it now, including any change the backend made itself during a solve; equal, value for value, to `getColCosts`, `getColBounds`, `getRowBounds` and `getColumn` (`LpIfaceConformanceViews`). |
| Infinity | An infinite bound reads `+-kLpInf`, never `+-1e20` or the backend's own sentinel. Input bounds with \|v\| >= `kLpInfiniteBound` are infinite. |
| Entry order in a column | Unspecified, but the same as `getColumn` reports. HiGHS keeps load order with added rows appended; callers must not infer a row from its position (stage 2 removed the one place that did). |
| Cache maintenance (cost) | Bound and cost caches: updated element-wise by the backend's own bound/cost edits, O(edited) per edit, plus one refresh (O(n + m)) after a solve if the solver may move bounds. Matrix cache: dropped on any structural edit (`addRows`, `addCols`, `delete*`, `changeCoefficient`, `loadModel`) and rebuilt lazily on the next `colwiseMatrixData` call, O(nnz) once per structural change, not per read. A node LP reads A at most a few times per structural change (cuts change between separation rounds, not between node re-solves). |
| Mutable solution | `mutableColValues` / `mutableColDuals` return the backend's solution storage; an edit lasts until the next mutating call and may be read by the backend's next solve (HiGHS: a basis built from the solution when none is valid). |

### Hatch list

| Site | Tag | Why |
|---|---|---|
| M8 root race (`HighsLpRelaxation::runRootRace`) | none since the [neutral race](#root-race-on-the-interface) | Was `LPIFACE-HATCH(M8)`: lanes were private `Highs` copies. Now every lane is an `LpSolverInterface` of the relaxation's backend from the factory; the dual stops through the request's interrupt flag; verdicts and logs read `LpSolveResult`; the winner's basis goes in through `setBasis`. HiGHS-only lane set-up (IPX / HiPO choice, relaxation tuning, IPM-phase clock) goes through `HighsLpBackend`'s set-up calls |

No other `highs()` call remains in the MIP layer. M9 (analytic centre)
builds its own `Highs` from the MIP model and never touches the relaxation's
LP, so it needs no cast.

Other `HighsLpBackend` uses in the MIP layer, none of which carries a
setting with a neutral meaning (tolerances, seed, limits, threads,
parallelism, output, presolve and method all go through `LpSettings` or
the request):

| Use | Kind |
|---|---|
| construction: `setEntry(kOptimizeLp)`, `setBarrierSolver` (HiPO or IPX), `applyRelaxationTuning` | HiGHS set-up (solve entry, which barrier code, the five forwarded MIP simplex options) |
| `setProfiling`, `setSingleThreadedProfiling` | HiGHS set-up (profiling target `optimizeLp` dereferences) |
| `loadModel`: `loadHighsLp` | load path (no copy); `fromHighsLp` + `loadModel` elsewhere |
| `disablePrimalBoundPerturbation` | HiGHS tuning, path and performance only |
| M7: `setProfiling`, `setEntry`, `setBarrierSolver` | HiGHS set-up of the recovery instance |
| `rootRaceEligible`: `from() != nullptr` | refuses the HiGHS-only race on other backends |
| `exportLp`, `getBasis`/`setBasis` (HighsBasis forms), `toLpBasis`, `loadModel` fallback | static conversions `toHighsLp`, `toHighsBasis`, `fromHighsBasis`, `fromHighsLp` (no instance) |

### Deviations

| Plan | Implementation | Reason |
|---|---|---|
| Callers switch to the query methods | Zero-copy views for bounds, costs and A (decision 1); `getModel` for full copies | Hot paths |
| Interface as stage 1 left it | Added: `numNonzeros`, the five `*Data` views, `colwiseMatrixData`, `getModel`, `colBasisStatus` / `rowBasisStatus`, `currentSolveState`, `mutableColValues` / `mutableColDuals`, `basisInverseRowDense`, `tableauRowDense`, `dualFeasibilityTolerance`, `LpSettings::iteration_limit` and `LpSettings::parallel`; changed: an unknown infeasibility is always `+kLpInf`, `kModelEmpty` is decided from the row bounds, a time limit <= 0 stops at once; backend set-up `setHighsOptionValue`, `initializeSingleThreadedProfiling`, `setBarrierSolver`, `sampleNodeResolveIterations` (the last removed since, with the frozen-randvec guard) | Each replaces a raw read or write the MIP layer made; all are neutral concepts (the dense rows exist because HiGHS's dense and sparse B^{-1} kernels differ in the last bits, and the cuts used the dense ones) |
| `run()` switches on `HighsModelStatus` | Switches on `LpStatus`. An LP without columns (HiGHS `kModelEmpty`, which the backend now reports as optimal or infeasible from the row bounds; the static map gives `kUnknown`) is recognised by its column count and keeps its unexpected-status branch; `kObjectiveTarget` (merged into `kUnknown`) needs `objective_target`, which no relaxation sets; `kHighsInterrupt` is a MIP status, never an LP one | Status table rule |
| Cumulative sticky time limit | Per-solve `time_limit` | Same value at each solve, up to the microseconds between two `getRunTime()` calls; a solve outside `run()` (`removeCuts`) and a copy now see a fresh limit rather than the last `run()`'s absolute one. Matters only when the limit binds |
| Warnings printed `modelStatusToString` | `lpStatusToString` (M8's own lines keep HiGHS's) | Neutral status names |
| Dead `ipm_logging` / `dump_ipm_lp` blocks and commented-out code in `run()` | Removed | Raw `Highs` calls in compiled-out branches |
| HighsSearch's last-resort re-evaluation set `solver = "ipm"` | `setDefaultMethod(kBarrier)` | `run()` names every solve's method, so neither ever decided anything |
| -j 2 control comparison | -j 1 only | Not reproducible on the baseline: two identical -j 2 runs differ on 8 of 11 bilevel runs, and still on 5 with `--serial-tree` (root race grace and parallel probe are wall-clock based). The 6 plain-MIP runs are reproducible at -j 2 and identical between arms |

Upstream quirk found on the way: `HighsInfoStruct::valid` has no
initialiser, so `Highs::getInfo().valid` is indeterminate until the first
model load. `currentSolveState` does not read it while the model status is
`kNotset` (nothing loaded, never solved, or invalidated): it reports
`kWarning` with `kNotSolved`.

### Validation

Baseline: the stage 1 head (477347df0a) built from a clean export with the
same flags. Candidate: each commit group and the final head. Deterministic
fields: the full solving report minus wall-clock lines (status, primal and
dual bound, gap, solution checks, nodes, repair LPs, LP iterations,
synthetic ticks with their strong-branching, separation and heuristic
split, cuts per separator, heuristic successes). Two baseline runs at -j 1
are identical.

| Control set (-j 1) | Result |
|---|---|
| 11 BOBILib runs: interdiction40-7, 2AP05-1, general30-30-10-20-20-2, interKP-400-100-3-1, OR5x500-0.25_7.dat-100, bmilplib_410_10, eil33-2_0_100, enigma-0.500000, air05-0.100000; `mip-lp`: bmilplib_410_10 (600 nodes), general30-30-10-20-20-2 (30,000 nodes) | identical after commits 49a63d8005, b5b435bf3b, be63d84175, 1c451d31b2 and at the head |
| 6 plain MIPs through `highs`: bell5, lseu, dcmulti, gesa2, flugpl, infeasible-mip0 | identical at the same points |
| enigma-0.100000 (BOBILib miplib3) read as a plain MIP: the feasibility pump runs twice (48 cost changes); added in the review round so later stages keep pump coverage | identical |
| M7 forced (node iteration limit 5, both arms patched alike): 7 runs, 2-82 recoveries each | identical |

Coverage, counted by an instrumented build of the head (counters at each
path's entry; 35 runs: the control set plus 18 more `check/instances`
MIPs at `--threads 1`; total count / runs where it fired):

| Path | Count | Runs |
|---|---|---|
| node LP solves (`resolveLp` / all relaxation solves) | 119,748 / 122,027 | 25 |
| dives (`HighsSearch::dive`) | 39,716 | 19 |
| strong-branching solves (`Playground::solveLp`) | 1,662 | 7 |
| node basis stores / installs | 50,830 / 44,698 | 20 |
| Farkas proofs / degenerate-dual corrections | 15,839 / 6,029 | 13 / 14 |
| tableau separator / complementarity cuts' dense tableau | 596 / 2,629 | 13 / 10 |
| CLNS work-deadline stops (eil33, interKP) | 64 | 2 |
| frozen-randvec guard trips (guard since removed) | 17 | 7 |
| sub-MIPs / `exportLp` (sub-MIPs and restarts) / restart exports | 73 / 50 / 9 | 12 / 9 / 7 |
| M3 rounding LPs / M4 (enigma) / M7, unforced (flugpl, infeasible-mip0) | 237 / 7 / 6 | 8 / 1 / 2 |
| feasibility pump: entered / ran (flugpl, infeasible-mip0) | 4 / 2 | 4 / 2 |

The pump returns at once on the two `mip-lp` runs (complementarity
present) and is not entered at all on bell5, lseu, dcmulti, gesa2, egout or
p0548: the root runs it only while no incumbent exists, and a breakpoint
on `HighsPrimalHeuristics::feasibilityPump` never fires there. The control
set therefore also carries enigma-0.100000 read as a plain MIP, where the
pump runs twice (48 cost changes) and is identical between base and
candidate. Every
`exportLp()` was compared with the raw `getLp()` field by field
(structure, names, model name, `bilevel_` residue, flags): 0 mismatches.

Time limit binding (status and no crash only; not bitwise): interKP at
`-t 1/2/3` and air05 at `-j 2 -t 1/2/3` end with "Time limit reached"
(exit 3), dcmulti at `--time_limit 0.05/0.3` likewise (exit 1, as on the
baseline); up to 3 node LP solves per run stop with `kTimeLimit` (the MIP clock catches the rest between solves).

At -j 2 (and -j 3 with a zero race grace) the race path runs, lanes win
and their basis installs with a 0-iteration warm re-solve as on the
baseline; statuses and objectives agree with the baseline within its own
-j 2 variation.

Tests: full `ctest` (280, including `unit_tests_all`), `ctest -R beers`
(112), and each `[lp_iface]` case on its own (31).

Neutrality check (case-insensitive since stage 2):

```bash
grep -niE 'highs|ekk|synthetic' beers/lp_iface/LpSolverTypes.* \
  beers/lp_iface/LpSolverInterface.*
```

The only allowed hit is:

| Hit | Where |
|---|---|
| the design-note path `beers/docs/lp_solver_interface.md` | file headers of `LpSolverTypes.h` and `LpSolverInterface.h` |

Anything else is a defect: backend examples belong in `HighsLpBackend.h`.

## Stage 3: λ-cleanup LP on the interface

`HighsLambdaCleanupWorker` (`mip/HighsLambdaCleanup.{h,cpp}`) owns its LP
as `std::unique_ptr<LpSolverInterface>`, made by
`createLpSolver()`. Both of its programs go through it:
`run()` (pair-branching cleanup, on the tree search's, the root overlay's
and the CLNS search's workers) and `repairAtFixedPrimal()` (the
user-solution dual repair, on its own worker). The cleanup code names no
HiGHS option, status or call; another backend would serve it unchanged.
No flag, environment knob or default changed, so `solver_options.md` is
untouched.

### Option and call audit

Every write the cleanup made on its raw `Highs`, and where it went:

| Before (raw `Highs`) | Now | Why |
|---|---|---|
| `new Highs()` | `createLpSolver()` | factory |
| `output_flag = false` | `LpSettings::output = kOff` (the backend's silent construction already sets it) | neutral meaning |
| `presolve = off` | `LpSettings::presolve = kOff` | neutral meaning |
| `simplex_iteration_limit = 10000` (`run()`) | `LpSettings::iteration_limit = 10000`, sticky via `configure()` | neutral meaning; every solve uses it |
| `simplex_iteration_limit = cap` or `kHighsIInf` (repair, every call) | `LpSettings::iteration_limit = cap` or `kLpCountInf`, at build (decision 3) | neutral meaning |
| `time_limit = getRunTime() + max(0, remaining)` once per call | `LpSolveRequest::time_limit = max(0, remaining)` on every solve (decision 1) | neutral meaning |
| clamp: `setCallback` + `startCallback(kCallbackSimplexInterrupt)` comparing `cumulativeSyntheticTick()` with `stop_tick` | `LpSolveRequest::work_deadline = stop_tick` while `worker.clamp` (decision 2) | neutral meaning (work limit) |
| `runAuxiliary`: `threads = auxiliarySolveThreads()`, `parallel = off` | `LpSettings::threads = LpThreads::kSerial` | neutral meaning; the backend applies exactly `runAuxiliary`'s two writes at each solve |
| `setProfiling(mipsolver.profiling_)` | `HighsLpBackend::from()->setProfiling` | HiGHS set-up (the profiling target HiGHS's solve dereferences) |
| `simplex_carry_densities`, `simplex_carry_dse_weights = true` | not set: both options were removed with the fork's simplex tuning | HiGHS tuning with no neutral meaning; performance only |
| `passModel(HighsLp)`, row-wise | `loadModel(LpModel&&)`, column-wise (decision 4) | neutral load |
| `changeColsBounds(0, n-1, ...)`, `changeColsCost(set)`, `changeRowBounds(row, lo, up)` | `changeColBoundsRange`, `changeColCosts`, `changeRowBounds(1, &row, ...)` | one-to-one |
| `clearSolver()` + `runAuxiliary()` | `solve()` with `LpStart::kCold` | request field |
| `getModelStatus()`, `getInfo().simplex_iteration_count`, `run()`'s `HighsStatus` | `LpSolveResult::status`, `simplex_iterations`, `solve()`'s `LpReturn` | neutral result |
| `getSolution().col_value`, `getLp().num_col_` | `colValues()`, `numCols()` | neutral accessors |
| `cumulativeSyntheticTick()` (worker `ticks()`, the clamps' stops) | `effort()`; `HighsLambdaCleanupWorker::lpEffort()` for the current LP | one unit is one tick exactly |

The only `HighsLpBackend` use is the `from()` set-up block in
`buildWorkerLp` (the profiling target). It writes no setting with a
neutral meaning.

### Decisions

1. **The time limit is per solve.** Before, one absolute deadline
   (`getRunTime() + remaining`) was set at the start of each `run()` /
   repair call and stayed sticky across its two or three solves (warm,
   cold retry, mixed-row probe). Now each solve carries `remaining`
   read from the MIP clock just before it. Both put the deadline at the
   outer limit on the MIP clock, up to the microseconds between two clock
   reads; it matters only when the limit binds. An infinite outer limit
   gives `kLpInf`, which leaves the limit alone, so the old
   `outer_tl < kHighsInf` test is gone.
2. **The clamp is a work deadline on every solve while `clamp` is set.**
   `stop_tick` is already in the LP's own counter, which is what
   `work_deadline` means, so it passes through unconverted (the HiGHS
   backend's callback predicate is the old lambda's). Before, the callback
   was installed when the LP was built, if `clamp` was set at that moment.
   Every owner sets `clamp` before the worker's first build and never
   clears it (root overlay: always; CLNS: `det_effort()`, a process
   constant, on a fresh search), so testing `clamp` at solve time is the
   same set of solves. A clamped stop now reports `kWorkLimit` instead of
   HiGHS's `kInterrupt`; both fall back unclassified, as before.
3. **The repair's iteration cap is set at build.** The cap depends on the
   float-set size, which is fixed per structure generation, and a new
   generation rebuilds the LP; so the cap the old code wrote on every call
   was the one already set. As a request field it could not express
   "unlimited over a sticky 10000" (`kLpCountInf` there means "leave the
   configured limit"), as a setting it can.
4. **The model is built column-wise.** The closure is assembled row-wise
   and transposed with each column's rows in increasing order: the order
   HiGHS's `ensureColwise` produced from the old row-wise `HighsLp`. The
   -j 1 control below is bitwise identical, so the LP HiGHS holds is too.
5. **`runAuxiliary` stays.** Its remaining callers are the SD root
   aggregation probe and EF solve (`HighsSdRootAggregate.cpp`, stage 4)
   and `TestAuxiliarySolve.cpp`; the backend's `kSerial` calls its
   `auxiliarySolveThreads()`. (Deleted in stage 4a, once those moved.)
6. **Effort keeps its arithmetic.** `ticks()` is `ticks_retired +
   lpEffort()`, as before with `cumulativeSyntheticTick()`. The CLNS
   clamp keeps its `ticks() - ticks_retired` expression, which is not
   bitwise `lpEffort()` in floating point.

### Deviations

| Plan / before | Now | Reason |
|---|---|---|
| A failed `passModel` was ignored | A failed `configure` or `loadModel` (or a `nullptr` factory) leaves the worker without an LP; `run()` falls back (counted under `fallbacks` / `error`), the repair reports `lp-failed` | No LP that may not match the closure. Never reached in the control runs |
| After a failed `run()` the old code read `getModelStatus()`, which a refused run leaves at the previous solve's value | A failed solve reports `kError`, so it is never taken for `kOptimal` | Interface contract. `fallback error` is 0 in every control run at -j 1 and -j 2 |
| Stage plan: bitwise at -j 2 | Bitwise only where the baseline itself reproduces at -j 2 | As stage 2 found, the -j 2 baseline varies between identical runs |

No new escape hatch: the cleanup never reaches `HighsLpBackend::highs()`.
The tagged-cast count stays at one (M8).

### Validation

Baseline: the stage 2 head (763f3f6589) exported and built with the same
flags. Control set: stage 2's 18 runs plus six cleanup-heavy runs
(2AP05-2, general20-20-10-20-20-4, xuLarge500-1, interKP-100-100-1-1,
plusBCPIns_10_7_1, nexp-150-20-8-5_0_100 at 1,500 nodes), all with
`BEERS_LAMBDA_CLEANUP_STATS=1`. The deterministic fields are stage 2's plus
the `[lambda-cleanup]` counters (all but its wall times). The default `-t`
(3600) is finite, so every cleanup solve carries a time limit.

| Check | Result |
|---|---|
| -j 1, 24 runs | identical (status, bounds, nodes, LP iterations, ticks, cleanup counters). Cleanup fired on 16 of the 17 bilevel runs (interdiction40-7 has none): 18,165 calls on enigma-0.5, 9,856 on 2AP05-1, 8,079 on general30 `mip-lp`; cold retries, infeasibility prunes (180 on enigma) and fallbacks included |
| Work clamp binds | eil33-2_0_100: 17 of 42 cleanups stop at the CLNS work deadline, xuLarge500-1: 7 of 140 (both counts drop to 0 with `BEERS_DETERMINISTIC=0`, which turns the CLNS clamp off). Identical at -j 1 |
| Repair path | `beers-test-user-heur child` cases `det` (60 repairs), `flooddet` (64), `flood` (32), `nodebudget` (13), `bogus`, `nodeaccept`: identical repair counters and reports |
| -j 2, two runs per arm | Cleanup runs in both arms on every run where it ran at -j 1 except plusBCPIns (closes at the root at -j 2 in both arms); `error` = 0 throughout. Statuses and objectives agree, except general30 `mip-lp`, a node-limited run whose incumbent varies the same way in the baseline (below) |
| -j 2, self-reproducible baseline | bmilplib_410_10, eil33-2_0_100, general20-4, interKP-100-1-1, interdiction40-7, nexp, plusBCPIns, xuLarge500-1 and the 7 plain MIPs: identical to the candidate, both runs |
| -j 2, bmilplib_410_10 `mip-lp`, 6 runs per arm | both arms vary (the baseline 5 + 1, the candidate 4 + 1 + 1); the modal report is bitwise the same in both |
| -j 2, general30 `mip-lp`, 16 runs per arm (6 here plus the reviewer's 10 + 10, interleaved) | node-limited (30,000 nodes), varies in both arms: the baseline's own -j 2 variation. Primal 300039.914 is the most common value in both arms, and 399808.914 occurs in both (baseline 3 of 16, candidate 4 of 16); cleanup error fallbacks 0 in every run |

Tests: full `ctest` (280), `ctest -R beers` (112), each `[lp_iface]` case
on its own (32). The new `LpIfaceAuxiliaryPattern` pins the cleanup's
pattern against the raw recipe on a thread of a -j 2 scheduler: a
factory instance with `kSerial`, `presolve` and `output` off and a sticky
iteration limit (at stage 3 also the two carries, since removed), edited (range costs, one row by the
set form) and re-solved warm, cold under a binding work deadline and cold
again, bitwise equal to `runAuxiliary` with a permanently installed clamp
callback. The neutrality check prints only the allowed hits.

Timing (Mac, sequential, alternating order, 7 runs; 5 for nexp; rough):
median wall and median cleanup time (the stats line's `time=`), candidate
over baseline, all runs identical in their deterministic fields:

| Instance | Cleanup calls | Wall | Cleanup time |
|---|---|---|---|
| 2AP05-1 | 9,856 | 1.005 | 1.001 |
| 2AP05-2 | 9,949 | 0.994 | 0.990 |
| enigma-0.5 | 18,165 | 0.994 | 0.997 |
| general30 `mip-lp` | 8,079 | 1.002 | 1.005 |
| nexp-150-20-8-5_0_100, 1,500 nodes | 1,601 | 0.996 | 1.002 |

No per-solve overhead is visible on the tiny LPs (about 50 us per
cleanup on 2AP05).

## Stage 4a: repair and SD root LPs on the interface

The last three MIP-layer LP solves moved: the certification repair LP of
`transformNewIntegerFeasibleSolution` (M10: the persistent `repair_lp_` and
the fresh LP of the non-persistent arm, since removed, `mip/HighsMipSolverData.cpp`) and
the SD root aggregate's plain-LP probe (M12) and extended-formulation LP
(M13, `beers/mip/HighsSdRootAggregate.cpp`). Each is a
`createLpSolver()` instance; the site code names no HiGHS
option, status or call, so another backend would serve all three unchanged.
`runAuxiliary` lost its last caller and is gone. No flag, environment knob
or default changed; `solver_options.md` changed only where it named the
deleted mechanism (the `-j` row).

Confirmed by reading, not migrated: M9 (`startAnalyticCenterComputation`)
solves with `run_centring` on IPX or HiPO (out of scope), and the two
`Highs h` of `HighsSdRootAggregate.cpp` (the degenerate linear row and the
corner / aggregated rows) only `passModel`, `addRow` and `getLp` to append
rows to the presolved model: no solve.

### Option and call audit

M10, the repair LP:

| Before (raw `Highs`) | Now | Why |
|---|---|---|
| `new Highs()` | `createLpSolver()` | factory |
| `setProfiling(mipsolver.profiling_)` | `HighsLpBackend::from()->setProfiling` | HiGHS set-up (`optimizeLp` dereferences the target) |
| `optimizeLp()` | `setEntry(HighsLpEntry::kOptimizeLp)` at set-up, then `solve()` | HiGHS set-up: the MIP's minimal solve entry |
| `output_flag = false`; dead `debug_report` branch (`log_dev_level`, `highs_analysis_level`) | `LpSettings::output = kOff`; branch removed | neutral meaning |
| `primal_feasibility_tolerance` = `mip_feasibility_tolerance`, at most 1e-7 with row pairs | `LpSettings::primal_feasibility_tolerance`, same value | neutral meaning |
| `presolve` = `choose`, or `off` under `mip_root_presolve_only` | `LpSettings::presolve` = `kDefault` or `kOff` (decision 4) | neutral meaning |
| `solver = simplex` | `LpSettings::method = kDualSimplex` (HiGHS: `solver = simplex` and `simplex_strategy` = dual, its default) | neutral meaning |
| `threads`, `parallel` not written (HiGHS defaults 0 and `choose`) | `LpSettings::threads = kSerial` (decision 2) | neutral meaning |
| inherited: no `passOptions`, so every other option (`dual_feasibility_tolerance` 1e-7, `random_seed` 0, ...) at HiGHS's defaults | left at the backend's defaults (decision 3) | nothing came from the MIP |
| `time_limit = getRunTime() + max(remaining, 0.1)` before each solve | `LpSolveRequest::time_limit = max(remaining, 0.1)` | neutral meaning; the 0.1 s floor kept |
| `setCallback` at build; `startCallback` / `stopCallback` around a capped solve; `repair_stop_tick_ = ticks0 + cap` | `LpSolveRequest::work_limit = cap` (`kHighsInf`, which is `kLpInf`: none); `repair_stop_tick_` removed | neutral meaning (decision 5) |
| `cumulativeSyntheticTick()` delta per solve | `LpSolveResult::work` | one unit is one tick exactly |
| `getInfo().simplex_iteration_count` | `LpSolveResult::simplex_iterations`, a failed solve's -1 not summed | neutral result |
| `getModelStatus()`: `kInterrupt`, `kOptimal`, `kInfeasible`, `kTimeLimit` | `LpSolveResult::status`: `kWorkLimit` or `kInterrupted`, `kOptimal`, `kInfeasible`, `kTimeLimit` (decision 6) | status table |
| `getBasis().valid`, `getNumCol()`, `getNumRow()` | `basisValid()`, `numCols()`, `numRows()` | neutral queries |
| `changeColsBounds(0, n-1, ...)`, `changeRowsBounds(0, m-1, ...)`, required `kOk` | `changeColBoundsRange`, `changeRowBoundsRange`, required `kOk` | one-to-one |
| `passModel(HighsLp)` | `HighsLpBackend::loadHighsLpInto` (decision 1) | load path |
| `getInfo().primal_solution_status == kSolutionStatusFeasible`; `getSolution()` | `lastResult().primal_status == kFeasible`; `colValues`, `colDuals`, `rowValues`, `rowDuals`, `primalValuesValid`, `dualValuesValid` into the `HighsSolution` | neutral result and accessors |
| `modelStatusToString` in the `-V` `[repair]` line | `lpStatusToString` | neutral names |

M12, the SD plain-LP probe:

| Before (raw `Highs`) | Now | Why |
|---|---|---|
| `Highs probe` | factory instance | factory |
| `applyRelaxationSolverOptions`, neutral part: `output_flag` off, `random_seed` = the MIP's, `primal_feasibility_tolerance` = `mip_feasibility_tolerance`, `dual_feasibility_tolerance` = a tenth of it | `HighsLpRelaxation::relaxationSettings` through `configure()` | the inherited MIP settings reach every backend |
| `applyRelaxationSolverOptions`, HiGHS part: `simplex_scale_strategy` (and an environment override that switched scaling off, since deleted), `simplex_dual_edge_weight_strategy`, `dual_simplex_cost_perturbation_multiplier`, `simplex_freeze_random_vectors`, `simplex_carry_densities`, `simplex_carry_dse_weights`, `simplex_price_strategy`, `simplex_update_limit` | `HighsLpRelaxation::applyRelaxationTuning` through `from()`; since the fork's simplex tuning was removed it forwards only `simplex_dual_edge_weight_strategy`, `dual_simplex_cost_perturbation_multiplier`, `simplex_price_strategy`, `simplex_update_limit` and `simplex_scale_strategy` | HiGHS options with no neutral meaning; path and performance only |
| `output_flag = false` (again) | in `relaxationSettings` | neutral meaning |
| `solver`, `presolve` not written (HiGHS: `choose`, `choose`) | `kDefault` (unchanged) | the backend's own choice, as before |
| `runAuxiliary` | `LpSettings::threads = kSerial` | neutral meaning |
| `time_limit = remaining` (on the fresh instance's clock); `remaining <= 0` returns before the solve | `LpSolveRequest::time_limit = remaining`; the early return kept | neutral meaning (decision 5) |
| `passModel(plainlp)` (copy) `!= kOk` | `loadHighsLpInto(*probe, plainlp)` `!= kOk` | load path |
| `run() == kError`; `getModelStatus() == kOptimal` | `solve() == kError`; `LpSolveResult::status == kOptimal` | neutral result |
| `getSolution().col_value` (gate, `sd_plain_rootlpsol`) | `colValues()` | neutral accessor |
| `getBasis().valid`; `sd_probe_basis = getBasis()` | `basisValid()`; `getBasis(LpBasis)` + `toHighsBasis` (decision 7) | the MIP keeps a `HighsBasis` |
| `getInfo().simplex_iteration_count` (`sd_probe_iters`, `-V`) | `LpSolveResult::simplex_iterations` | neutral result |
| `modelStatusToString` in the "not optimal" verdict | `lpStatusToString` | neutral names |

M13, the SD extended formulation:

| Before (raw `Highs`) | Now | Why |
|---|---|---|
| `Highs ef` | factory instance | factory |
| `output_flag = false`, `presolve = on` | `LpSettings::output = kOff`, `presolve = kOn` | neutral meaning |
| `runAuxiliary` | `LpSettings::threads = kSerial` | neutral meaning |
| inherited: a default `Highs` (tolerances, seed, `solver = choose`) | the backend's defaults (decision 3) | nothing came from the MIP |
| `time_limit = remaining`; `remaining <= 0` returns | `LpSolveRequest::time_limit = remaining`; early return kept | neutral meaning |
| `passModel(std::move(plainlp))` | `loadHighsLpInto(*ef, std::move(plainlp))` | load path |
| `addCols(nl, 0, -inf, inf, 0, nullptr, nullptr, nullptr)` | `addCols(nl, ..., 0, starts, nullptr, nullptr)` with `nl` zero starts | the contract's start array; HiGHS reads none with no nonzeros |
| `addRow(lo, up, ...)` per block row | `addRows(1, &lo, &up, nnz, &zero, ...)` per row | `Highs::addRow` is exactly `addRows(1, ...)` |
| `run() == kOk` and `kOptimal` | `solve() == kOk` and `kOptimal` | neutral result |
| `getSolution().row_dual` (aggregation) | `rowDuals()` | neutral accessor (in the interface since stage 1) |
| `getInfo()` iterations and objective (`-V`) | `LpSolveResult::simplex_iterations`, `objective` | neutral result |
| `modelStatusToString` in the "not solved" verdict | `lpStatusToString` | neutral names |

The interface needed nothing new for M13: `addCols`, `addRows`, `presolve`
and `rowDuals` were all core. `HighsLpBackend` uses added: M10 `setEntry`
and `setProfiling` at set-up, M12 `applyRelaxationTuning` at set-up (both
HiGHS set-up with no neutral meaning), and the static `loadHighsLpInto`
(conversion, no instance access). M13 has none.

### Decisions

1. **One load helper.** `HighsLpBackend::loadHighsLpInto(solver, lp)`
   loads a `HighsLp` into any backend: `loadHighsLp` (no copy, annotation
   channels forwarded) on the HiGHS adapter, `fromHighsLp` + `loadModel` on
   any other; both refuse a non-continuous integrality. The relaxation's
   `loadModel` spelled out the same two branches and now calls it too. It
   lives on the adapter, not in the neutral layer, because it takes a
   `HighsLp`.
2. **The repair LP states its thread policy.** It never wrote `threads` or
   `parallel`, but it was already a serial solve on the calling thread:
   `optimizeLp` never reads `threads` (only `run()` does, in
   `initializeMultiThreading`), and HiGHS's dual simplex never reads
   `parallel` (`HEkk::chooseSimplexStrategyThreads` keeps the serial dual;
   only HiPO reads it). `kSerial` is that meaning, and keeps a backend whose
   default is parallel from using it here. On HiGHS its two option writes
   are inert: `LpIfaceRepairPattern` matches the raw recipe bitwise while
   the two instances' `parallel` options differ.
3. **Backend defaults stay backend defaults.** The repair LP and the EF
   never inherited MIP options: their dual feasibility tolerance, seed and
   the rest were HiGHS's defaults. They are left at the backend's defaults
   rather than pinned to HiGHS's values, which would encode one backend's
   defaults as if they were the MIP's settings. The probe did inherit the
   MIP's (through `applyRelaxationSolverOptions`); those now reach every
   backend through `relaxationSettings`. Whether another backend needs
   pinned tolerances here is a calibration question
   ([open question 4](#open-questions)).
4. **"choose" is the backend's choice.** The repair LP wrote `presolve =
   choose`, which is HiGHS's default: `kDefault`. `mip_root_presolve_only`
   still turns it off. The EF's explicit `on` is `kOn`.
5. **Limits are per solve.** The repair LP already set its time limit
   before each solve; the request carries the same `max(remaining, 0.1)`.
   The probe and EF wrote `remaining` as an absolute limit on a fresh
   instance's run clock; the backend now writes `getRunTime() +
   remaining`. The two are identical: HiGHS starts the run clock only when
   a solve starts (`Highs::calledOptimizeModel`, `timer_.start()`), so on a
   fresh instance `getRunTime()` reads 0. The repair's tick cap becomes `work_limit`, relative to
   the solve's start: the backend's stop is `effort() + cap`, the old
   `ticks0 + cap` (a unit is a tick, the conversion multiplies by 1.0), and
   an infinite cap installs nothing, as the old code started no callback.
   `result.work` is the old tick delta, so `repair_cold_ticks_`, the warm
   cap and the cold-redo budget keep their values.
6. **Statuses.** A capped stop is `kWorkLimit` (HiGHS `kInterrupt`);
   `kInterrupted` is treated the same, though nothing else can interrupt
   this LP. Merged statuses: HiGHS's `kModelEmpty` is now `kOptimal` or
   `kInfeasible` from the row bounds (it counted as a lost warm solve), and
   `kObjectiveTarget` is `kUnknown` (lost either way). An empty repair LP
   would need an `orig_model_` without columns; whatever its row bounds, it
   certifies nothing either way.
7. **The probe basis stays a `HighsBasis`.** `seedRootLpFromVacuousProbe`
   edits it in HiGHS's index space (as stage 2 decision 3 left
   `firstrootbasis`). The probe's `LpBasis` is converted with
   `toHighsBasis` into a fresh `HighsBasis`, with `useful = valid` as
   `HighsLpRelaxation::getBasis` does; statuses and validity round-trip
   exactly (the HiGHS basis carries no payload), and the seed converts it back on install.
8. **`runAuxiliary` is gone.** `beers/mip/HighsAuxiliarySolve.h` keeps only
   `auxiliarySolveThreads()`, which the backend's `kSerial` applies.
   `AuxiliarySolveThreads` (`[parallel]`) now solves a `kSerial` factory
   instance on the outer solve's thread, a scheduler worker and a fresh
   thread, and checks the `threads` and `parallel` options the backend set
   (`2`, `2`, `1`; `off`); it still shows the raw `threads = 1` trap.
   `LpIfaceAuxiliaryPattern` compares against the old recipe written out
   in the test (`rawSerialRun`).
9. **The relaxation's option block lost its plain-`Highs` half.**
   `applyRelaxationSolverOptions` and the option sink that wrote either to
   a `Highs` or to the backend existed only for the probe. What remains is
   `relaxationSettings` (neutral) and `applyRelaxationTuning` (HiGHS),
   which the node LP and the probe share.

### Deviations

| Before | Now | Reason |
|---|---|---|
| A failed repair `passModel` was ignored and the LP solved whatever it held | A failed factory, `configure` or load leaves no repair LP: the repair fails (`-V`: `status=no-lp`) | No LP that may not match the model. Never reached in the control runs |
| A failed repair solve's iteration count (-1 after an invalidating error) was summed | not summed | `LpSolveResult` contract. Never reached |
| A failed probe set-up was a failed `passModel` | a `nullptr` factory or failed `configure` also counts as "plain probe solve failed"; for the EF, as "EF not solved to optimality" | Same verdicts. Never reached |
| HiGHS status names in `-V` lines and in the two non-optimal SD verdicts | `lpStatusToString` (a capped repair solve reads `Work limit`, not `Interrupted by user`; an EF that never ran reads `Not solved`, not `Not Set`) | Neutral names; no deterministic field changes |
| Stage plan: bitwise at -j 2 | Bitwise only where the baseline reproduces itself | As in stages 2 and 3 |

### Hatch census

No new escape hatch: none of the three sites reaches
`HighsLpBackend::highs()`. The tagged-cast count stayed at one
(`LPIFACE-HATCH(M8)`) until the [neutral race](#root-race-on-the-interface)
removed it; it is 0 now. The raw `Highs` objects left in `highs/mip`:

| Site | Why it stays |
|---|---|
| `HighsMipSolverData::startAnalyticCenterComputation`, `Highs ipm` (M9) | Out of scope: an IPX / HiPO solve with `run_centring` |
| `HighsLpRelaxation::runRootRace`, the lane `Highs` copies (M8), behind the one tagged cast | Out of scope at the time: HiGHS-specific racing (on the interface since the [neutral race](#root-race-on-the-interface): no raw `Highs` left there) |
| `HighsLpRelaxation::rootLpMethods`, `Highs h` | Asks whether this build accepts `solver = hipo` for the race's lane list (M8); no model, no solve |
| `HighsSdRootAggregate.cpp`, two `Highs h` (the degenerate linear row; the corner and aggregated rows) | Model editing: `passModel`, `addRow`, `getLp` append rows to the presolved model; no solve |

### Validation

Baseline: the stage 3 head (72809d1273) exported and built with the same
flags (Release, `BUILD_BEERS`, `ALL_TESTS`). Candidate: the stage 4a head.
The deterministic fields are stage 3's plus the default-view `SD root
block` row and, in the `-V` runs, every `[repair]` line and the
`[sd-root-agg]` gate, EF and seed lines (wall times stripped). Where each
site fires in the control set (`-j 1`):

| Site | Runs |
|---|---|
| repair LP (M10) | 8 of the 17 bilevel runs: enigma-0.5 (83 repairs, all infeasible), 2AP05-1 (4), bmilplib_410_10 `mip-lp` (3), air05-0.1, eil33-2_0_100, xuLarge500-1 (2 each), general30 `mip-lp`, plusBCPIns_10_7_1 (1 each) |
| probe (M12) | 14 runs; a vacuous gate (no EF, the probe basis seeds the root LP) on bmilplib_410_10 in both modes and xuLarge500-1 |
| EF (M13) | the other 11: 2AP05-1/-2, general20-4, general30 (both modes), interKP-100-1-1, interKP-400-3-1, interdiction40-7, OR5x500, plusBCPIns, nexp (14,013 EF iterations) |

| Check | Result |
|---|---|
| -j 1, 24 runs (stage 3's control set, enigma-0.1 included for the pump) | identical, `SD root block` rows and `Repair LPs` counters included |
| -j 1 with `-V`, 11 site-firing runs | identical: 91 `[repair]` lines (status, iterations, ticks, warm/cold counters, certified, objective) and 18 `[sd-root-agg]` gate / EF lines (margin, iterations, EF objective) |
| persistent repair LP off (the `tmp_lp` path, since removed), 6 runs with `-V` | identical; 89 fresh-LP repairs |
| Warm cap forced to bind (both arms patched alike: `kRepairWarmTickFactor` 0.05, floor 0), 4 runs | identical; 4 warm solves stopped at the work cap and redone cold (`cold_redo` up to 3) |
| User-heuristic child cases `det`, `flooddet`, `flood`, `nodebudget`, `bogus`, `nodeaccept` | same verdicts in both arms (wall-time lines aside) |
| -j 2, control set, two runs per arm | the sites fire in both arms on the same runs: 16 `SD root block` rows (11 EF, 3 vacuous gates) in every run, 147-218 repair LPs per sweep; no failed probe, EF or repair solve (`plain probe solve failed`, `EF not solved`, `status=Error` / `no-lp`: 0) and λ-cleanup `error` 0. Statuses and objectives agree on every run except general30 `mip-lp` (below) |
| -j 2, self-reproducible baseline | bmilplib_410_10, eil33-2_0_100, general20-4, interKP-100-1-1, interdiction40-7, nexp, plusBCPIns, xuLarge500-1 and the 7 plain MIPs: identical to the candidate, both runs |
| -j 2, `-V` site set, two runs per arm | per run 9 probe gates, 7 EF solves, 2 vacuous gates and 135-172 `[repair]` lines in both arms; none failed |
| -j 2, general30 `mip-lp`, 10 runs per arm | node-limited (30,000 nodes) and not reproducible in either arm: 8 distinct primal values in the baseline's 10 runs, 9 in the candidate's; 300076.914 and 399808.914 occur in both. The baseline's own -j 2 variation, as in stage 3 |

Tests: full `ctest` (280), `ctest -R beers` (112), each `[lp_iface]` case on
its own (35), `AuxiliarySolveThreads` retargeted as above. The new
`LpIfaceLoadHighsLpInto` covers both load paths (a backend that does not
identify as HiGHS takes `fromHighsLp` + `loadModel`) and their refusal;
`LpIfaceRepairPattern` pins M10 against its raw recipe on the `optimizeLp`
entry (cold presolved; warm after full bound resets under a binding relative
work cap; warm uncapped); `LpIfaceExtendedFormulationPattern` pins M13's
`addCols` / `addRows` / presolve-on pattern and its row duals against the
raw recipe. The neutrality check prints only the allowed hits; the neutral
layer did not change in this stage.

Performance: the sites are cold. The repair LP runs once per published
point that fails `solutionFeasible` (in the -j 1 control: 83 on enigma-0.5,
1-4 on seven runs, none on the rest); the probe and the EF run at most once
per solve. No timing comparison was made.

## Stage 4b: bilevel auxiliary LPs on the interface

Every LP the bilevel layer solves outside the KKT MIP and PADM now runs on a
`createLpSolver()` instance: the strategy-cut Kelley LP
(B2), the four Slater LPs (B3-B6), greedy's follower, HPR-seed and dual LPs
(B7-B9, both `BilevelGreedy` instances: `greedy_` and `user_greedy_`), the
rounding polish LP (B10), the dual-vertex search's three LPs (B11-B13), the
user-solution dual completion LP (B14) and the follower recession check's
direction LP (new since the inventory; `follower_unboundedness.cpp`). The
site code names no HiGHS option, status or call, except the documented
HiGHS-only set-up below; another backend would serve
every one of them unchanged. B17-B19 (packing price search) and
`kkt_packing_price.cpp` exist only on the packing branches, not here. No flag,
environment knob or default changed; `solver_options.md` changed only where
it named a deleted function (the row of greedy's lifetime-clock switch, since removed).

### The shared preset (`beers/data/aux_lp.{h,cpp}`)

`hgs_aux_lp` (deleted) was hgs_init plus `threads`, output, optional
presolve off and an optional absolute `time_limit`; `hgs_optimize` added a
thread swap and `hgs_status` the status mapping. They become:

| Before | Now | Why |
|---|---|---|
| `output_flag`, `log_to_console` = output | `LpSettings::output`; `log_to_console` through `HighsLpBackend::from()` | neutral meaning; console logging is HiGHS's own sink |
| `presolve = off` (or left at `choose`) | `LpSettings::presolve = kOff` (or `kDefault`) | neutral meaning |
| `threads = T`, then `hgs_optimize`'s swap (attached > 1 and `threads == 1`: `threads = attached`, `parallel = off` for the call) | `aux_lp_threads(T)`: `T == 1` -> `LpThreads::kSerial`; otherwise `kFixed` with `num_threads = T` (decision 1) | neutral meaning |
| hgs_init's `simplex_carry_densities`, `simplex_carry_dse_weights`, `simplex_freeze_random_vectors` | not set: the three options were removed with the fork's simplex tuning | HiGHS tuning, performance only |
| `time_limit = getRunTime() + remaining` | `LpSolveRequest::time_limit = remaining` | the backend adds `getRunTime()` itself: same value |
| absolute `time_limit = budget` on a persistent instance | `AuxLpLifetimeBudget`: `time_limit = max(0, budget - seconds solved so far)` (decision 2) | keeps what HiGHS's accumulating run clock made of it |
| tick clamp: `setCallback` + `startCallback(kCallbackSimplexInterrupt)`, `stop = cumulativeSyntheticTick() + x` | `LpSolveRequest::work_limit = x` | the backend's stop is `effort() + x * 1.0`, bitwise the old sum; same predicate |
| `cumulativeSyntheticTick()` deltas | `effort()` deltas | one unit is one tick |
| `hgs_status` | `aux_lp_exit_code(LpSolveResult)` | `kWorkLimit` and `kInterrupted` -> `TIME_LIMIT` (the clamp's `kInterrupt` did); `kError` -> `NUMERIC` (decision 6) |
| `hgs_add_var`, `hgs_add_vars`, `hgs_add_constr(s)`, `hgs_lb/ub` setters, `hgs_rhs`, `hgs_obj_coeff(s)`, `hgs_x` | `aux_lp_*` mirrors over `LpSolverInterface` | on HiGHS the same `Highs` calls in the same order (`addCol` is `addCols(1, ...)`, `changeColCost` is `changeColsCost(1, ...)`, the bound setters stay two separate edits); row names are not passed (no numeric effect) |
| `passModel(HighsLp)` | `aux_lp_load` = `HighsLpBackend::loadHighsLpInto` | load path (stage 4a decision 1) |

`hgs_optimize` and `hgs_status` stay, unchanged, for the KKT MIP (B1) and
the PADM blocks that are MIPs or QPs (B15/B16), which are out of scope; a
continuous linear PADM block is an interface LP
([PADM blocks](#padm-continuous-blocks-on-the-interface)).

### Per-site option and call audit

Everything not listed is the preset row above. "Inherited" means options a
site never wrote: all aux LPs were fresh `Highs` without `passOptions`, so
they ran at HiGHS's defaults, and still run at the backend's defaults except
where the tolerance verdict below pins them.

| Site | Before | Now |
|---|---|---|
| B2 Kelley (`strategy_cuts.cpp`), main thread, setup | `Highs kel` + `hgs_aux_lp(threads = configured)`; `ModelBuilder::hpr` into it; `detect(kel)`; `addRow` per cut; `hgs_optimize` per round, no time limit | `ModelBuilder::hpr` into a `Highs` used as a model only; `detect` on it; once the structure matches, an aux LP (presolve off, configured threads) loads it, takes the cut rows via `aux_lp_add_constr` and re-solves. A quadratic HPR (`hgs_num_qnzs > 0`) gets no closure (deviation 1) |
| B3 Slater HPR, main thread, setup | `hgs_aux_lp(threads, presolve off, time_budget)`; `simplex_strategy = 4`; sense max; `hgs_obj_coeffs` / `hgs_obj_coeff` flips | built as B2's model, loaded; `LpSettings::method = kPrimalSimplex` (HiGHS: `solver = simplex`, `simplex_strategy = 4`; `solver` was `choose`, which HiGHS's LP path runs as simplex); `changeObjectiveSense`, `changeColCostsRange`, `changeColCosts`; lifetime budget; tolerances pinned |
| B4 Slater CC | `hgs_aux_lp(threads, presolve off, time_budget)`; built by `hgs_add_var` / `hgs_lb` / `hgs_ub` / `hgs_add_constr`; `hgs_rhs` flips | the same edits through `aux_lp_*`; lifetime budget; tolerances pinned |
| B5 Slater screen | `hgs_aux_lp(threads, presolve choose, time_budget)`; objective replaced per round (`hgs_obj_coeffs`) | the same; `aux_lp_set_costs` (range form, as before); lifetime budget |
| B6 Slater certificate | `hgs_aux_lp(threads, presolve choose)`, no time limit | the same; tolerances pinned |
| B7 greedy follower `foll_`, own async thread | `hgs_aux_lp(1, presolve choose)` then `presolve` on/off per the first-solve mode (sticky); `give_budget`: `time_limit = getRunTime() + budget` (or `budget` with the lifetime-clock switch, since removed); optional tick clamp; `setSolution` warm start (opt-in) | `presolve = kOff` configured, the mode's choice as `LpSolveRequest::presolve` per solve; `solve_time_limit()` returns the per-solve limit (`=0`: lifetime reading); `work_limit`; the warm start through `setPrimalStart` when the backend has `kLpCapabilityPrimalStart` (review follow-up; it was a tagged hatch) |
| B8 greedy HPR seed `fc_hpr_` | `hgs_init` + output off + `threads = 1` (no `hgs_aux_lp`, presolve `choose`); `hgs_add_vars` / `hgs_add_constrs` | `aux_lp_settings(1, presolve default)`; `aux_lp_add_vars` / `aux_lp_add_constrs` |
| B9 greedy dual LP `dual_lp_` | `hgs_aux_lp(1, presolve choose)` + `passModel(HighsLp)`; `changeColsBounds(0, n-1)` | loaded; `changeColBoundsRange` |
| B10 rounding polish `polish_`, async | `hgs_aux_lp(1, presolve off, output = BEERS_ROUND_DEBUG)` + `passModel`; `time_limit = time_cap` (absolute) per solve | loaded; per-solve `time_cap - polish_secs_` (lifetime reading); `effort()` for `polish_ticks_used()` |
| B11 DVS `plp_`, async | `hgs_aux_lp(1, presolve off)`; `presolve = on` around the first pinned LP of a call; `run_lp`: `time_limit = getRunTime() + ...`, clamp `stop_tick_` (callbacks started under det) | `LpSolveRequest::presolve = kOn` on that solve; `time_limit`, `work_limit` per solve |
| B12 DVS `dlp_` (hand pivot) | `simplex_scale_strategy = 0` at build; `getBasis` statuses, `getBasicVariables`, `getReducedColumn(j, w, &nnz, idx)`; fresh `HighsBasis` (alien) + `setBasis` + `run`; dual start: `presolve = on`, `simplex_scale_strategy = 1`, `solver = ipm`, `ipm_iteration_limit`, restored afterwards | scale strategy through `from()` at build and around the presolved dual start (decision 5); `colBasisStatus` / `rowBasisStatus`, `basicHeader` translated to the walk's `j` / `-(i+1)` encoding, `tableauColumn` (decision 4), an `LpBasis` with `exact = false` + `setBasis`; dual start as request fields `presolve = kOn`, `method = kBarrier`, `ipm_iteration_limit` (restored by the backend), and under det the same `work_limit` as every walk LP, which on HiGHS bounds the clean-up after crossover exactly as the started clamp callback did |
| B13 DVS `elp_` | `HighsLp` copy of `plp_->getLp()` with original boxes, zero cost, offset 0, `passModel` | `plp_->getModel(LpModel)`, the same edits, `loadModel` (names and annotation residue dropped: neither reaches an LP solve; `from_bilevel_driver` only selects a log line) |
| B14 `user_dual_lp_`, std::async | `hgs_aux_lp(1, presolve off)` + `passModel`; `changeColsBounds`; `time_limit = getRunTime() + wall`; tick clamp; raw `run()` on the async thread | loaded; `changeColBoundsRange`; `time_limit`, `work_limit`; `solve()` on the async thread |
| recession check, main thread, bilevel presolve | raw `Highs`: `output_flag` off, `threads = T` (the resolved option, possibly 0), `presolve = on`, `solver = simplex`; `passModel` (row-wise `HighsLp`); `time_limit = remaining` on a fresh instance; `run()` | not the preset (it never had hgs_init's tuning): `LpSettings` output off, presolve on, `method = kDualSimplex` (`simplex_strategy = 1` is HiGHS's default), `kFixed` with `num_threads = T`; `aux_lp_load`; `time_limit = remaining` |

Thread context, for decision 1: B2-B6 and the recession check run on the
main thread during setup (the first may be the thread's first solve);
B7-B14 run on fresh `std::async` threads (no scheduler) -- greedy, rounding,
DVS and the dual completion are always launched that way.

### Tolerance verdicts

| Site | Depends on the backend's default tolerances? | Verdict |
|---|---|---|
| B2 Kelley | No. Each cut is a value-function minorant valid at every bilevel-feasible point by construction; the LP only chooses which valid cuts to add and reports a diagnostic bound | defaults |
| B3 Slater HPR | Yes: `alpha_i` and `phi_max` are LP optima that enter the committed dual bounds and the certificate row | **pinned** (primal and dual feasibility 1e-7, HiGHS's defaults: bitwise neutral) |
| B4 Slater CC | Yes: a CC bound is valid at any FEASIBLE CC point (primal feasibility) and is applied to the model's dual column ubs | **pinned** |
| B5 Slater screen | No: it only decides which CC LPs run; a wrong verdict costs a bound or a CC solve, never validity | defaults |
| B6 Slater certificate | Yes: the row added to the model is valid at a feasible certificate point | **pinned** |
| B7-B9 greedy | No: every candidate (primal and duals) is re-certified by the user-solution gate (`solutionFeasible`); the dual selection also has its exact value check. `user_greedy_`'s follower response is handed to user code, but nothing the solver concludes rests on it; a point the user submits is certified | defaults |
| B10 polish | No: a candidate, gate-certified | defaults |
| B11-B13 DVS | No: every walk point is a candidate the gate certifies | defaults |
| B14 dual completion | No: the completed vector is offered to the gate and certified | defaults |
| recession check | No: only `kImprovingDirection` is consumed (`ll_presolve.cpp`), and it rests on `certificate()` / `rational_direction()`, an exact check of the direction; "no direction found" concludes nothing | defaults |

Open question 4's argument covers the "defaults" rows: another backend's
defaults change strength or the chance of a find, never soundness.

### Decisions

1. **Thread policy = what `hgs_optimize` did, per thread context.**
   `aux_lp_threads(T)`: `T == 1` is `kSerial` (HiGHS: `threads` = the
   calling thread's scheduler size or 1, `parallel = off`), anything else
   `kFixed(T)`.
   - Async heuristic threads (B7-B14, `T = 1`): a fresh thread has no
     scheduler, so before `threads = 1` created a one-thread one; `kSerial`
     writes `threads = 1` too. Should one ever run on a scheduler worker,
     `kSerial` is the old swap (`threads = attached`, `parallel = off`).
     The only difference is `parallel = off` where the old code left
     `choose` with one thread: HiGHS's simplex never reads `parallel` and
     neither does IPX; only HiPO does (deviation 4).
   - Main thread at setup (B2-B6, `T` = the configured `threads`; recession,
     `T` = the resolved option): this may be the thread's FIRST solve, which
     creates its scheduler. `kSerial` would create a one-thread scheduler
     there, and the KKT MIP at `-j 2` would then be refused ("global
     scheduler has already been initialized"). `kFixed(T)` writes exactly
     the old `threads = T` (including `T = 0`, HiGHS's automatic count,
     which a raw `--highs-option threads=0` can produce; the neutral header
     now documents `num_threads = 0` as the backend's automatic count). With `T == 1` the old swap
     applied, so `kSerial`. The recession check used raw `run()` without
     the swap; `kFixed` for every `T` is that.
2. **Lifetime budgets.** Slater (`time_budget` per LP), the rounding polish
   (`time_cap` per solve) and greedy with its lifetime-clock switch set
   wrote an ABSOLUTE `time_limit` on a persistent instance. HiGHS reads it
   against the instance's accumulated run clock, so it was a budget over
   every solve of that instance (the pathology greedy's knob documents).
   The per-solve limit that keeps that reading is the budget less the
   seconds the instance has solved for (`LpSolveResult::seconds`, steady
   clock around the backend call, which measures the same span as HiGHS's
   run clock up to microseconds). Only matters when the budget binds:
   `-t 6` on xuLarge500-1 with the Slater dual bounds in row mode with the
   alpha LP (both since removed) stops
   the HPR LP in both arms (at LL row 95 / 89, wall-dependent either way).
   For the polish this preserves a latent bug (known issue 1 below).
3. **Model builders stay on `Highs`.** `ModelBuilder::hpr` writes a `Highs&`
   (B2, B3). Rather than duplicate it, the HPR is built on a `Highs` used as
   a model only and loaded with `aux_lp_load`; another backend would take it
   through `fromHighsLp`. The simple models (CC, screen, certificate,
   `foll_`, `fc_hpr_`) are built directly on the interface with the same
   edit sequence as before, so HiGHS holds the identical model.
4. **B12: the tableau column keeps HiGHS's order.** The walk's ratio test
   breaks near-ties (`ratio <= tbest + 1e-12` and `|w_i| > lw`) in the
   order the nonzeros are listed, so the position-ordered list stage 1 gave
   would change pivots. `HighsLpBackend::tableauColumn` now makes the
   indexed `getReducedColumn` call, as the walk did: same FTRAN, same dense
   values, the HVector order (kernel order below 10% density, position order
   above). Stage 1 avoided that call for `basisSolveInterface`'s
   null-pointer branch (`count > num_row`), which is unreachable after
   `HFactor::ftranCall`'s `reIndex()`. The header comment now says the
   nonzeros come in the backend's order, as for `basisInverseRow`. The basis
   statuses, the basic header (`getBasicVariables`' `-(i+1)` encoding is
   computed from the header's `num_col + i`) and the pivoted basis (an
   `LpBasis` with `exact = false`: HiGHS gets a fresh alien `HighsBasis`,
   as before, payload none) are all core or `kLpCapabilityTableau`; a
   backend without the tableau would answer from the stage 5 shadow
   (`LpHighsShadow`), as the capability table says. Nothing B12 needs is
   HiGHS-specific except the scale strategy (decision 5).
5. **The walk's scale strategy stays HiGHS tuning.** `dlp_` runs with
   `simplex_scale_strategy = 0`, and 1 around the presolved dual start. It
   has no neutral meaning (numerics, not the result contract), so it goes
   through `from()->setHighsOptionValue`; another backend ignores it. Unlike
   the other set-up it is toggled around one solve, not only at build,
   which the access rule allows for performance-only tuning (it was
   amended for this). Scaling does have analogues in other LP solvers, so a
   coarse `LpSettings` (or request) scaling toggle is a candidate once a
   second backend shows what the common ground is.
6. **Statuses and errors.** `hgs_optimize` threw on a `kError` return
   unless the model status was `kSolveError`, and `hgs_status` threw on
   statuses it did not list (`kModelEmpty`, `kLoadError`, ...). The
   interface reports a failed solve as `kError`, which `aux_lp_exit_code`
   maps to `NUMERIC` -- what `kSolveError`, the only error status an LP
   solve produces in practice, mapped to. So nothing throws now; the sites'
   "not optimal" branches handle it. It is not silent, though (review
   follow-up, restoring the intent of `highs_model_ops.h`'s note that a
   non-throwing mapping must not turn an error into an ordinary "not
   optimal"): the first failed solve of each instance prints
   `[aux-lp] <site>: LP solve failed (backend ..., native status N)` on
   stderr. Before, the exception was fatal at setup (Kelley, Slater) and
   swallowed by the heuristics' `std::async` catch (greedy) or printed under
   `BEERS_ROUND_DEBUG` only (polish). `kModelEmpty` cannot occur (every aux
   LP has columns) and is decided from the row bounds anyway.
7. **One new optional capability.** Maximize sense
   (`changeObjectiveSense`), objective replacement (`changeColCosts`,
   `changeColCostsRange`), the tableau and the basis calls were all there.
   The greedy follower's opt-in warm start needed a primal start, which has
   a neutral meaning (a crash hint), so it became
   `kLpCapabilityPrimalStart` + `setPrimalStart(num, values)` rather than a
   hatch (review follow-up): without the capability the call is a
   `kWarning` no-op. `LpIfacePrimalStart` pins it bitwise against
   `setSolution` + `run` (adlittle, avgas; at and off the optimum; presolve
   on and off) and `LpIfaceConformancePrimalStart` checks, over every
   available backend, that a start changes no optimum. Otherwise the
   neutral layer changed in comments only (tableau column order;
   `num_threads = 0`) and in the work-limit contract (decision 8).
8. **Partly counted methods (review follow-up).** The DVS IPM dual start
   ran with the tick clamp started, so under `det` the simplex clean-up
   after crossover stopped deterministically at the walk's budget. The
   interface used to refuse any work limit on barrier, which left that
   clean-up bounded only by the wall net (and the outcome machine-load
   dependent). The contract now says a backend may count only part of a
   method's work (documented per backend) and that a method honours the
   limit when it stops within its counted part; `honoursWorkLimit` takes
   the request's crossover toggle. HiGHS barrier honours it whenever
   crossover can run; the backend's callback already stopped the clean-up
   (`kCallbackSimplexInterrupt` is started for any work stop), so the IPM
   dual start carries the walk's `work_limit` again, exactly the old
   clamp. Without crossover barrier counts nothing and is still refused,
   so a caller cannot mistake an unbounded interior point for a bounded
   one. `LpIfaceMethodLimits` pins a binding clean-up stop (gas11) against
   the raw clamp bitwise.

### Deviations

| Before | Now | Reason / reach |
|---|---|---|
| A quadratic HPR (leader objective with `Hu`/`Gu`) made the Kelley and Slater "LPs" QPs | Kelley adds no cuts; Slater reports "no bound: HPR LP not built" | The interface is LP-only. Slater zeroes the objective, so its QP was a latent bug (the Hessian stayed); Kelley's minorants are linear. Reached only on a QUADOBJ instance whose structure matches (none in the control set) |
| Exceptions from `hgs_optimize` / `hgs_status` (load/model errors, unlisted statuses) | `kError` -> `NUMERIC`, handled as "not optimal", reported once per instance on stderr | decision 6; never reached in the runs below |
| `parallel` left at `choose` on single-thread aux LPs | `kSerial` writes `parallel = off` | HiPO builds only (the DVS IPM dual start's `solver = ipm` can pick HiPO, which reads `parallel`); simplex and IPX ignore it |
| DVS `basicHeader()` needs a factorization; `getBasicVariables` would have built one | `read_dual_state` fails (`dual-start-fail` / `pivot-fail`) without one | HiGHS keeps the factorization after every optimal simplex solve, including the presolved and IPM dual starts (postsolve ends in a simplex clean-up); not reached |
| Work charged for a failed DVS solve read HiGHS's iteration counts | `LpSolveResult` reports -1 on `kError`, charged as 0 | never reached |
| A failed polish `passModel` was ignored (the restore originals then read an empty model) | no polish LP; `run()` returns false, and no later fire retries (as before, the build happens once); the `[round] polish LP not built` line prints under `-V` / `BEERS_ROUND_DEBUG` only | not reached |
| The recession check's "auxiliary deadline rejected" branch | removed: the limit is a request field, and `remaining > 0` is finite | `setOptionValue` never rejected it |
| Slater/strategy-cut row and column names | not passed | no numeric effect |

### Known issues (pre-existing, kept)

All three exist on `origin/bilevel` and are tracked in
[issue #27](https://github.com/thkleinert/highs-bilevel/issues/27); fixing
the first two changes behaviour, so this stage keeps them.

1. **Polish lifetime budget:** each fire's `time_cap` was an absolute
   `time_limit` on the persistent `polish_`, read against its accumulated
   run clock, so once `polish_` has solved for longer than a fire's cap in
   total every later polish solve stops at once (kept as
   `time_cap - polish_secs_`, decision 2). #27
2. **Polish vector growth:** `build_polish` appends to `int_cols_`,
   `col_orig_` and `row_orig_` without clearing, so a rebuild after a failed
   `restore_bounds()` doubles every entry and `decode`'s key (its repeated
   `#<values>` section) stops matching earlier fires. #27
3. **mine-90-10_50_50 does not reproduce at `-j 1`, in either arm:** its
   `dvs-nopoint` fallback ends on its budget (`result=time-nofeas`) with the
   same LPs, moves and FTRANs, but the last elastic LP is stopped by the
   wall-clock safety net rather than the work limit, so its iteration count
   (82,068-82,082 over three runs per arm) depends on machine load. #27

### Hatch census

No new escape hatch: the tagged-cast count stayed at one (`LPIFACE-HATCH(M8)`;
0 since the [neutral race](#root-race-on-the-interface)).
The opt-in follower warm start (off by default,
measured negative, removed 2026-10-25; the capability stays in the interface
and its tests without a solver caller), which first went through a tagged
`Highs::setSolution` cast, used the optional capability `kLpCapabilityPrimalStart` /
`setPrimalStart` (decision 7; on HiGHS exactly that `setSolution`). Other `HighsLpBackend` uses in `beers`, none with a neutral
meaning: `make_aux_lp`'s set-up (`log_to_console` and
the auxiliary work accounting, `setWorkAccounting`), DVS's `simplex_scale_strategy`, and the static
`loadHighsLpInto`.

Raw `Highs` left in `beers`, none of which solves an LP:

| Where | Why it stays |
|---|---|
| `KktReformulation::model_` (B1) | The KKT MIP: out of scope |
| `PadmBlock::model_` (B15/B16) | The solver object a PADM block is built in, and solved in while it is a MIP or QP (`hgs_optimize`, `hgs_status_or` unchanged). A continuous linear block leaves it at its first solve ([PADM blocks](#padm-continuous-blocks-on-the-interface)) |
| `KktReformulation::add_strategy_value_root_cuts` `Highs hpr`, `slater::build_slater_hpr_lp` `Highs model` | `ModelBuilder::hpr` output, loaded into the aux LP; never solved |
| `InstanceLoader::mps_model_` | MPS read (`hgs_read` = `readModel`); no solve |
| `solver.cpp` `option_probe` | Resolves `-j` / `--highs-option` thread settings; no model |
| `const Highs&` readers: `gated_network::detect`, `sd_exact::leader_binarization_certified`, `strategy_cuts::family_cut_violation`, the greedy / rounding / DVS constructors, `ModelBuilder` | Read (or build) the KKT model; no solve |

### Validation

Baseline: the stage 4a head (68bb542474) exported and built with the same
flags (Release, `BUILD_BEERS`, `ALL_TESTS`). Candidate: the stage 4b head.
Deterministic fields: stage 4a's plus, in `-V` runs, every DVS line
(`[dvs-seeded]`, `[dvs-rootlp]`, `[dvs-nopoint]`: LPs, LP iterations, FTRANs,
moves, ticks, effort; wall fields stripped), `[greedy-sel]`, `[greedy-root]`
(`BEERS_FC_DEBUG=1`: seed and whether the HPR LP ran), `[strat-cuts]`,
`[slater]` (counts, bounds and LP counts; times stripped), the `Unboundedness`
row, and the root heuristics table rows without their time column.

Where each site fires (`-j 1`, both arms; the counts are identical):

| Site | Runs and activity |
|---|---|
| B2 Kelley | tree-25_1-3-3_001 (19 cuts), tree-50_3-3-1_003 (12), tree-80_3-3-1_004 (14), rndgraph-50_1-3-3_002 (120) |
| B3-B6 Slater (row mode with the alpha LP; removed since) | bmilplib_410_10: 2 screen + 278 aux LPs, 112 of 574 duals covered and tightened, certificate row 112 nonzeros; xuLarge500-1: 2 + 353, 151 of 700, 151 |
| B7 follower LP | every greedy completion row: 2AP05-1/-2/-15, lseu-0.9, T1-6-3, air04-0.1, rndgraph, tree-*, momentum1_0_100, enigma-0.5, interKP-*, ... |
| B8 HPR seed | neos-933966_50_50 with the coupling gate of the completion off (a switch removed 2026-11-19; the gate, always on now with its threshold fixed at coupling 0.10, keeps this coupling-0.3 instance out), `mip_max_nodes=1`: the HPR LP runs twice and wins (`seed=hpr`) |
| B9 dual LP | momentum1_0_100: 1 candidate violates the effective dual box, 1 selected |
| B10 polish | the Polish rows of the same runs (1-2 per run) |
| B11/B12 walk (seeded, root-LP lanes) | 2AP05-2: 1,217 pinned LPs, 316 pivots, 13,575 tableau columns; 2AP05-15: 974 / 150 / 6,201; 2AP05-1: 764 / 330 / 14,438; enigma-0.5: 282 / 249 / 16,486; plusBCPIns_10_7_1: 138 / 134 / 14,969; lseu-0.9: 130 / 112 / 13,152; interKP-100-1-1: 368 / 111 / 10,894; general20-30-20-20-20-8: 1,553 / 85 / 3,725 |
| B12 presolved IPM dual start (`dvs-nopoint`) | satellites2-40_50_50 (reproducible); mine-90-10_50_50 (not: known issue 3) |
| B13 elastic gap LP | mine-90-10_50_50: its `dvs-rootlp` lane runs 490 gap LPs (17 pivots) and is identical in every run of both arms; its `dvs-nopoint` fallback (1,503 more) is not reproducible (known issue 3). No other instance found reaches the feasibility phase (espresso at `-t 15`, the site and control sets), so B13's bitwise claim rests on that lane plus the code argument: `elp_` is `plp_`'s model through `getModel` with the same bound, cost and offset edits, names and annotation residue dropped, and neither reaches an LP solve |
| B14 dual completion | `beers-test-user-heur` `primal` (completed, certified, injected) and `primaldeadline` on tree-25_1-3-3_001; `user_greedy_` (B7-B9) in `response`, `respopt` (general20-20-10-20-20-4, hp1.dat-100) and `accept` |
| recession check | the direction LP runs ("no improving direction found") on 8 of the 17 control-set bilevel runs (bmilplib_410_10 both modes, general20-4, general30 both modes, interKP-100-1-1, interKP-400-3-1, xuLarge500-1) and on T1-6-3, general20-30-8, xuLarge1000-3; the improving-direction path is `beers_unit_follower_unboundedness` and `beers_follower_unboundedness_*` |

| Check | Result |
|---|---|
| -j 1, stage 4a's control set (24 runs, enigma-0.1 as a plain MIP for the pump, two `mip-lp` runs) | identical |
| -j 1, the 17 control-set bilevel runs again with `-V` | identical, every site line included |
| -j 1, 17 site-firing runs (`-V`, `BEERS_FC_DEBUG=1`, the knobs above) | identical except mine-90-10_50_50, which varies in both arms (known issue 3; its `dvs-rootlp` line is identical): Kelley rounds and bounds, Slater counts and bounds, greedy selection and seed lines, every DVS line (LPs, LP iterations, FTRANs, moves, ticks, effort), heuristics table rows, reports |
| Slater tolerance pin (separate commit) | the two Slater runs identical again |
| Review follow-ups, -j 1 again on the follow-up head: the 17 site runs plus 4 with the follower warm start on (2AP05-2, lseu-0.9, momentum1, T1-6-3; the start changes the run on lseu and momentum1, so it is live), the 24-run control set, the 12 user-heuristic child cases | identical except mine-90-10_50_50 (known issue 3: only the `dvs-nopoint` iteration count, 82,075 vs 82,073) |
| User-heuristic child cases `det`, `flooddet`, `flood`, `nodebudget`, `bogus`, `nodeaccept`, `primal`, `primaldeadline`, `response`, `respopt` (2), `accept` | same verdicts in both arms (wall-time lines aside), all exit 0 |
| `LpIfaceDualVertexPattern` (new) | the walk's sequence on adlittle and 25fv47 -- statuses, header, every nonbasic column's tableau column (values and order, some not in position order), alien pivot basis, re-solve -- bitwise the raw recipe over 6 moves each |
| -j 2, site and control sets, two runs per arm | every site fires in every run with the same counts as at -j 1 where the run reproduces (Kelley cuts, Slater LP counts, selection, HPR seed, DVS LPs and pivots, polish rows, recession verdicts); no failed or refused solve. Statuses and objectives agree on every run except general30 `mip-lp` (node-limited, varies in both arms as in stages 3/4a) and air04-0.1 (Optimal in all four, primal bounds within the gap tolerance, varies in both arms) |
| -j 2, self-reproducible baseline | 9 of 17 site runs (T1-6-3, momentum1, rndgraph, both Slater runs, tree-*, xuLarge1000-3) and 15 of 24 control runs (stage 4a's eight bilevel runs plus the 7 plain MIPs): identical to the candidate. The other runs differ between the baseline's own two runs, and between the candidate's |

Tests: full `ctest` (280), `ctest -R beers --no-tests=error` (112), each
`[lp_iface]` case on its own (38 after the review follow-ups; `LpIfaceTableau` now also compares the
tableau column with the raw indexed call). The neutrality grep prints only
the allowed hits.

Performance (Mac, sequential, alternating order, 7 runs; 5 for
general20-30-8 and momentum1; rough): median wall, candidate over baseline,
and the median DVS wall (the `[dvs-*]` lines' `time=`), deterministic fields
(nodes, LP iterations, DVS LPs and LP iterations) identical in every run:

| Instance | What is hot | Wall | DVS wall |
|---|---|---|---|
| 2AP05-2 | DVS 1,217 LPs, 13,575 tableau columns | 0.998 | 0.97 |
| 2AP05-15 | DVS 974 LPs, 6,201 tableau columns | 0.976 | 1.04 |
| general20-30-20-20-20-8 | DVS 1,553 LPs | 0.935 | 1.01 |
| lseu-0.900000 | DVS 130 LPs / 13,152 tableau columns; greedy, polish | 1.004 | 1.00 |
| momentum1_0_100 | greedy follower + dual selection LP | 0.985 | -- |

No per-solve overhead is visible: a DVS pinned LP is about 0.1 ms here, and
the interface adds a request apply/restore and a virtual call per solve.

## Conformance and contract details

The bitwise cases of `beers/check/TestLpSolverInterface.cpp` are HiGHS-only. The
conformance cases loop over every compiled backend
(`conformanceBackends()`; in this build the HiGHS adapter), so a new
backend is tested against the contract without new tests:

| Case | Asserts on every backend |
|---|---|
| `LpIfaceConformanceSolve` | 2x1, avgas, adlittle, 25fv47, the row-kinds LP, a ranged LP (both senses), infeasible, unbounded; presolve default/off/on: status; objective within 1e-7 of raw HiGHS; primal and dual feasibility, `c - A^T y = d`, activities, objective with offset, dual signs and complementarity against the basis statuses; live state equals the snapshot |
| `LpIfaceConformanceDualSigns` | the ranged LP's unique primal and dual solution equals HiGHS's to 1e-9 in both senses; the ranged rows' statuses |
| `LpIfaceConformanceBasisRoundTrip` | get -> set -> get; 0-iteration warm re-solve on the same instance, a fresh one, and every other available backend (statuses equal up to `kLower`/`kUpper` on equality rows and fixed columns); `clearSolverState` drops the basis |
| `LpIfaceConformanceEdits` | column bound, cost, row bound (kind changes ranged -> one-sided -> equality -> free -> ranged), infinite inputs, coefficient, sense and offset edits: the held model is exactly the edited one, and the warm re-solve matches a from-scratch solve |
| `LpIfaceConformanceAddDelete` | `addRows` (all row kinds, an empty row), `addCols` (with and without entries), `deleteRowsRange` / `Mask`, `deleteColsRange` / `Mask` (mask output): held model and warm re-solve against scratch |
| `LpIfaceConformanceFarkas` | warm dual simplex after an edit to infeasibility: a ray, and the proof inequality holds; cold with presolve: no ray or a valid one |
| `LpIfaceConformanceTableau` | header (basic, distinct, basic `'G'`/free/`'R'` logicals on the ranged LP), `B^{-1}B = I` against `[A I]`, tableau rows = `B^{-1}_p A`, tableau columns (unit at basic structurals, consistent with the rows), dense = sparse, positive edge weights, range refusals |
| `LpIfaceConformanceLimits` | relative and absolute work limits (`kWorkLimit`, work >= limit, < full), barrier under a work limit where it counts all work, preset interrupt (with an exhausted work limit too), interrupt raised mid-solve on greenbea, iteration and time limits (also negative), cutoff, the maximisation-cutoff refusal, call outcomes, restoration |
| `LpIfaceConformanceMethods` | primal simplex, barrier with default/on/off crossover reach the optimum; crossover on gives a basis; a missing method is refused before any work |
| `LpIfaceConformanceClone` | configured tolerance, model, views, basis copied; effort 0; 0-iteration warm solve; independence; destruction order |
| `LpIfaceConformanceThreads` | `kSerial` and `kFixed(1)` solves on a fresh thread |
| `LpIfaceConformanceViews` | the zero-copy views equal the query methods ([Views and caches on other backends](#views-and-caches-on-other-backends)) |
| `LpIfaceConformancePrimalStart` | a primal start changes no optimum (stage 4b, decision 7) |
| `LpIfaceConformanceCrossedBounds` | crossed row and column bounds (edits in a batch, loads, added rows) are accepted and reported as given; the next solve is `kInfeasible` with 0 iterations, 0 work and no ray, while any stays crossed; uncrossing matches a from-scratch solve; a 1e-10 crossing solves |
| `LpIfaceConformanceCrossedBoundsWarm` | a warm re-solve with a crossed column or row is `kInfeasible` (0 iterations, 0 work, no ray) on every backend and on the HiGHS `optimizeLp` entry; crossings carried by an added row and removed by deletions |
| `LpIfaceConformanceInvalidBounds` | `[+inf, ...]` / `[..., -inf]` refused by loads (previous model kept), bound edits and adds |
| `LpIfaceConformanceIndexRange` | out-of-range indices on every indexed call and duplicate entries in added rows/columns refused, nothing changed |
| `LpIfaceConformanceEmptyModel` | column-less LPs (optimal / infeasible from the row bounds), the empty model |
| `LpIfaceConformanceRowwiseHighsLp` | a row-wise `HighsLp` whose matrix leaves its own `num_col_` / `num_row_` at 0 (as the follower recession check builds its direction LP) loads into every backend: `fromHighsLp` takes the dimensions from the LP, as `Highs::passModel` does |
| `LpIfaceConformanceBarrierNoSpuriousCutoff` | a barrier solve of an infeasible LP whose iterates diverge, with no cutoff in the request, never reports `kObjectiveCutoff` |

The contract details below were settled by these cases; each holds for
every backend.

### Crossed bounds

Every load and edit accepts `lower > upper`, and the views report it.
While a row or column crosses by at least the primal feasibility tolerance,
the next solve returns `kInfeasible` with no ray, no iterations and 0 work,
and may drop the basis; a narrower crossing may be solved with consistent
bounds, for every request, hints included. HiGHS does this in
`calledOptimizeModel` (`infeasibleBoundsOk`; its load returns `kWarning`,
which the header allows), which both entries, `run` and `optimizeLp`,
reach. The MIP never reaches a crossed solve (domains snap crossings below
the feasibility tolerance, wider ones mark the domain infeasible, and every
`resolveLp` caller checks `infeasible()` first). The HiGHS backend keeps a
crossed count, `num_crossed_`: bound edits update it for the entries they
touch (O(k)); loads, clones, external changes, deletions while it is
nonzero and solves while it is nonzero recount (HiGHS snaps narrow
crossings in place), and added rows/columns are checked on their own. No
solve path of the HiGHS backend reads the count.

- **What the views show.** A crossing below the primal feasibility
  tolerance is solved, not answered: HiGHS snaps the bounds in its model
  (`infeasibleBoundsOk`: to the lower end if it is an integer, else the
  upper end if it is, else the midpoint), so its views show the snapped
  bounds after the solve. The contract allows this ("the views may show
  what the backend solved"): a row given as `[4 + 1e-10, 4]` shows
  `[4, 4]` after the solve and keeps it under a later 1e-9 tolerance
  (`LpIfaceConformanceCrossedBounds`).
- **Which tolerance.** The verdict compares the crossing with the
  backend's primal feasibility tolerance, so backends with different
  defaults can judge the same crossing differently unless
  `LpSettings::primal_feasibility_tolerance` is configured. The MIP always
  configures it (`relaxationSettings`: the MIP feasibility tolerance), so
  the node LP, the probe and the repair LP get the same verdict on every
  backend; an auxiliary LP left at the backend default does not.

### Invalid bounds

A lower bound of `+inf` or an upper bound of `-inf` (`[+inf, +inf]`,
`[+inf, -inf]`, `[+inf, 5]`, `[5, -inf]`; `|v| >= 1e20` counts as
infinite) has no feasible point. Contract (`lpBoundsValid` in
`LpSolverTypes.h`, the edit section of `LpSolverInterface.h`): such a bound
is invalid, and a load, bound edit or add refuses it with `kError` and the
model unchanged. HiGHS refuses every such edit and add but keeps the model
of a refused `passModel`, so the HiGHS backend checks loads (`loadModel`,
`loadHighsLp`; O(n + m), loads only) and relies on HiGHS for edits.
`LpIfaceConformanceInvalidBounds` covers the four pairs on loads (the
previous model kept), set and range bound edits and adds.

### Index and value validation

A refused HiGHS `addCols` could leave its cost appended to `col_cost_` (so
`getModel` returned a 5-cost model with 4 columns), and HiGHS also appends
an `addCols`' cost and bounds (an `addRows`' row bounds) before it refuses
a coefficient with `|a| >=` its `large_matrix_value`. Every backend
therefore checks the add vectors first through the base class's
`validAddVectors` (starts tiling `[0, num_nz]`, indices in range, no index
twice in one vector, every value finite with `|a| < kLpLargeMatrixValue`,
1e15 in `LpSolverTypes.h`: HiGHS's default `large_matrix_value`;
O(num + num_nz) amortised, marks kept between calls) and refuses with
`kError` before touching its solver. A HiGHS run with a raised
`large_matrix_value` still gets the neutral 1e15 limit on adds. Only error
paths are affected: the MIP's cut rows never reach 1e15 (HiGHS refused
them before), and the `-j 1` control is identical.

Every other indexed entry point (the `change*` set and range forms,
`changeCoefficient`, `delete*Range`, `getColumn`, `getRow`, the tableau
positions and columns) refuses out-of-range indices. A set-form edit
(`changeColCosts`, `changeColBounds`, `changeRowBounds`) that lists an
index twice breaks the header's "no duplicates" and is refused with
nothing changed: HiGHS checks it itself, so the HiGHS backend's hot path
(the node LP's bound flushes) adds no check; a backend whose solver does
not check uses the base class's `validIndexSet` (range and duplicates,
O(k), no allocation once its marks have grown).
`LpIfaceConformanceIndexRange` checks all of them, and that nothing
changed (counts after each call, the held model, the warm optimum).

### Equality rows, column-less LPs, factorization

1. **Equality rows' status.** On an equality row or a fixed column a
   nonbasic `kLower` and `kUpper` are equivalent (`LpBasisStatus`): a
   backend may report either (HiGHS reports `kUpper` for the row-kinds
   LP's equality row) and `setBasis` accepts either.
   `LpIfaceConformanceBasisRoundTrip` installs the swapped statuses
   (0-iteration re-solve).
2. **A column-less LP's objective** (`LpStatus::kOptimal`) is the offset.
   HiGHS reports 0 for its `kModelEmpty`, so the HiGHS backend reports the
   offset in `fillResult` and `objectiveValue()` for `kModelEmpty` only.
   Bitwise neutral for the solver: `HighsLpRelaxation::run` sends a
   column-less LP to its error branch before reading an objective, and the
   stage 4b audit found no column-less auxiliary LP.
3. **Factorization after edits** (`hasFactorization`): it may be false
   after `setBasis` or after any edit until the next solve; when true it
   describes the current basis and matrix. HiGHS keeps it across bound (row
   and column) and cost edits and drops it on any coefficient change,
   `setBasis` and structural edits. `LpIfaceConformanceTableau` checks
   `B^{-1}B = I` against the current matrix after each edit whenever a
   factorization survives. Every current tableau caller solves first; the
   DVS walk (B12) sets its pivoted basis and re-solves before reading.

## Stage 5b: one factory for every site

Stage 5b put every interface site on one factory call that reads nothing
but the node-engine choice: MIP-layer sites build with
`createLpSolver(lpNodeEngineFromOptions(options))` where the LP carries
routed hints and `createLpSolver(LpNodeEngine::kNone)` elsewhere; the
bilevel auxiliary LPs with `make_aux_lp(LpSettings)`, which builds with
`kNone`, except the LPs of the dual vertex search, the completion and the
polish heuristic: `make_aux_lp(LpSettings, host, owner)` builds those as the
engine composite when the host selects `bilevel_simplex_solver=beers-lp`
and has `bilevel_node_lp_heuristic_lps` on. There is no backend option (`--highs-option lp_backend=...` is
refused like any unknown option). The `Root LP` banner row lists the race lanes at the run's thread
count.

### Site coverage

| Site | Backend |
|---|---|
| M1 node LP, M2 dive, M5 complementarity LNS, M6 root probing, sub-MIP node LPs | the interface, with the MIP's node-LP engine options (`createRoutedLpSolver` in the `HighsLpRelaxation` constructor; copies through `clone()`; sub-MIPs copy the options) |
| M7 barrier recovery | the interface, no engine |
| M10 repair LP | the interface, with the MIP's node-LP engine options (`createRoutedLpSolver`) when `bilevel_node_lp_cold_solves` or `bilevel_node_lp_repair_lps` is on: the first uncapped solve with `kLpHintColdStart`, every other solve with `kLpHintAuxiliary` (tally row `repair`); no engine with both off |
| M12 SD probe, M13 EF | the interface, no engine |
| M11 λ-cleanup LP | the interface, with the MIP's node-LP engine options (`createRoutedLpSolver`) |
| B2 Kelley | the interface, engine composite with `kLpHintAuxiliary` on every solve (`make_aux_lp` with the run's feature controls; `bilevel_node_lp_strategy_cut_lps`); no engine with the control off |
| recession check | the interface, engine composite with `kLpHintAuxiliary` (`make_owned_lp` with the run's feature controls; `bilevel_node_lp_follower_check`); no engine with the control off |
| B14 dual completion | the interface, engine composite with `kLpHintAuxiliary` on every solve (`make_aux_lp` with the model's options as host; `bilevel_node_lp_user_duals`); no engine with the control off |
| B7-B9 greedy (completion), B10 polish, B11-B13 DVS | the interface, engine composite with `kLpHintAuxiliary` on every solve (`make_aux_lp` with a host; `bilevel_node_lp_heuristic_lps`); no engine with the control off |
| B1 KKT MIP (the branch and bound) | HiGHS: it is the MIP solver; only its LPs move |
| B15/B16 PADM | Continuous linear blocks: the interface (`make_lp_from`, [PADM blocks](#padm-continuous-blocks-on-the-interface)). MIP and QP blocks: HiGHS. PADM builds its blocks in `Highs` objects of its own (`hgs_init`, no `passOptions`), which take the node-LP engine controls of the host; in `mip-lp` and wherever a block is a MIP, that MIP's node LPs are routed as the host's |
| M8 root LP race | interface lanes since the [neutral race](#root-race-on-the-interface) |
| M9 analytic centre | HiGHS: its own `Highs` IPM with `run_centring`, not an interface site; it reads the MIP's model, not the LP backend |
| A plain LP through `Highs::run` | HiGHS (not an interface site) |

### Wall-time parity with the default build (metalgearray)

The HiGHS backend was compared with `ccbc00d` on Lungo (264 instances,
`-j 1`, 300 s, four jobs on separate L3 domains). The search was bitwise
identical, but the backend was +0.54 % SGM1 slower. `bab2_0_100` and
`bab6_0_100` were 6-10 % slower, all of it in the root dual simplex
(18.5 → 21.3 s with the same 52,859 iterations).

- **Cause: code layout, not the interface.** A PC-sampling profile (an
  `LD_PRELOAD` `SIGPROF` sampler, since `perf` is not permitted on that
  host) puts all of bab2's extra time in `HighsSparseMatrix::update`:
  935 → 1634 samples, every other function within noise. Its machine code
  is byte-identical in both builds. Only its address moved, so the
  18-byte row-search loop (`while (index_[iFind] != var_in)`, aligned to
  8 by GCC) now straddles a 64-byte boundary, where Zen 3 runs it about
  1.85x slower. The default build with `-DBEERS_PAD=32` reproduces 21.3 s.
  The PR build with `-DBEERS_PAD=16` gives 18.5 s.
- **Fix at the time, since removed.** `highs/CMakeLists.txt` compiled
  `util/HighsSparseMatrix.cpp` with `-falign-loops=32` on x86, so that the
  loop started on a 32-byte boundary and could not straddle a 64-byte one
  whatever was linked before it. The flag is gone with the rest of the
  fork's simplex tuning (see [untuned_lp_side.md](untuned_lp_side.md)):
  that file is built as HiGHS builds it, and where the loop lands depends
  on the link layout again.
- **Per-solve overhead.** Stack samples on `2AP05-4` (20k nodes) show no
  dominant interface cost. The largest item was `applyRequest` writing
  `threads` and `parallel` through `setOptionValue` (a linear name scan)
  on every λ-cleanup re-solve, about 0.5 % of samples. The backend now
  writes them only when they change.

Result at `45a9dc0f45`, with the same day's default arm and the same pins,
runner and affinity:

| | fixed / default | old PR / default | default / previous day's default |
|---|---|---|---|
| SGM1 (236 common) | 1.0000 [0.9989, 1.0011] | 1.0054 [1.0039, 1.0070] | 1.0007 [1.0000, 1.0013] |
| SGM10 | 0.9999 [0.9987, 1.0011] | 1.0053 [1.0036, 1.0075] | 1.0006 [0.9999, 1.0013] |
| bab2 / bab6 total (s) | 25.68 / 18.22 vs 25.71 / 18.28 | 28.32 / 19.53 | |

Solved counts were equal (236 + 28 time limits) with zero disagreements.
Nodes, iterations and ticks were identical on all 236 solved instances, and
primal and dual values were bitwise equal. The bootstrap resamples
instances, not repeats.

On `bab2`/`bab6`, three alternating repeats each on CPU 0 put the fixed
build within 0.1 s of default.

The two commits were measured together, so how much each one contributes
to the uniform part is not known.

Other HiGHS kernels sit on the same layout lottery. Any change that adds
code to libhighs can move one of them across a boundary, so treat a
lone, iteration-identical LP slowdown as a layout suspect first.

### Tests

Stage 5b's cases: `LpIfaceBackendOption` (default value, refusal of
unknown names, lower-casing, a MIP solved through the option),
`LpIfaceConformanceRowwiseHighsLp` and
`LpIfaceConformanceBarrierNoSpuriousCutoff`
([conformance table](#conformance-and-contract-details)). Default
behaviour: `-j 1` against 1a49a15b7f, 2AP05-1, enigma-0.500000 and
interdiction40-7 are identical (deterministic fields and full logs except
wall-clock lines).

### Root race on the interface

The M8 root race (`HighsLpRelaxation::runRootRace`, design and history in
[root_lp_racing.md](root_lp_racing.md)) no longer reaches a raw solver.

| Piece | Form |
|---|---|
| Lanes | `createLpSolver(lpsolver->kind())`, configured with the relaxation's `lp_settings_` (output off, `kFixed` threads); on HiGHS also `setEntry(kRun)`, `setBarrierSolver(ipx / hipo)`, `applyRelaxationTuning` and an IPM-phase clock through `setCallbackChain` |
| Lane sets | `ipx,hipo` on HiGHS (the generic lane names `barrier` and `primal` serve a backend other than HiGHS, by capability); HiPO only when `HighsLpBackend::barrierSolverAvailable` reports it |
| Model | `getModel` before the dual starts; each lane `loadModel`s it on its own thread after the grace |
| Lane solve | `kCold`, `kBarrier` + `crossover = kOn` (a `primal` lane: `kPrimalSimplex`), the dual's cutoff, the remaining wall clock, `interrupt` = the lanes' stop flag |
| Dual | the relaxation's own solve with `interrupt` = the dual's stop flag (raised by a winning lane) |
| Deadline | the launcher thread raises the lanes' flag when the MIP clock passes its limit |
| Verdict, log | `LpSolveResult` statuses and counts (`lpStatusToString`) |
| Winner | `getBasis` from the lane, `setBasis` on the relaxation, warm re-solve |
| Threads | the dual keeps its thread; the multithreaded lane (HiPO) takes the spare threads left after the single-thread lanes |
| Errors | lane work and thread starts are guarded (an error result instead of `std::terminate`); an RAII joiner stops and joins every thread on every exit |

`-j 1` never enters the race: the HiGHS `-j 1` path is bitwise unchanged
(deterministic report fields identical to the previous head on 2AP05-1,
enigma-0.5, interdiction40-7, eil33-2_0_100 and general30-10-2).

At `-j 2` and `-j 4` (motherbase, one job at a time, `taskset` on 2 / 4
physical cores, `-t 300`, `-V`) the neutral HiGHS race was compared with
the earlier raw-`Highs` race on 12 root-heavy instances: the same statuses,
objectives, winners (IPX on ex9/ex10/neos-631710/s250r10, dual elsewhere)
and wall times within 2 % (shifted geomean 1.004x, 9 common solved).

## PADM continuous blocks on the interface

PADM alternates between two blocks (`beers/padm/padm_block.h`): the 1st is
the high-point relaxation with a penalised objective, the 2nd the follower's
dual. `ModelBuilder` builds each in a `Highs` object. A block that is
continuous and linear at its first solve (no integer column, no quadratic
objective now or announced) is moved onto the interface there and stays:
`make_lp_from` (`beers/data/aux_lp.h`) creates a factory instance, passes the
block object's options (`passHighsOptions`), loads its LP and selects the
block work accounting (`setWorkAccounting(HighsLpWork::kBlock)`); the block
object keeps its options and drops the model. A block with integer columns
(the 1st block with certified integrality imposed, a `mip-lp` relaxation
mode) or a quadratic objective is solved in its `Highs` object as before.
Integrality is imposed before the first solve only (the host does it on a
freshly built problem); `PadmBlock::impose_integrality` requires it, so a
block never moves back from the interface.

| PADM operation | Before (on the block's `Highs`) | On the interface |
|---|---|---|
| solve | `hgs_optimize` (`Highs::run`) | `solve(LpSolveRequest)`, entry `kRun`, warm start |
| time limit | `time_limit = getRunTime() + limit` written before each solve | `LpSolveRequest::time_limit` (the same offset, restored after the solve) |
| tick clamp | a `kCallbackSimplexInterrupt` lambda comparing the block work with its value at the arm plus the clamp; `setPresolveWorkLimit(clamp / 26)` | `LpSolveRequest::work_limit` on an instance with `HighsLpWork::kBlock`: `effort()` is the same measure (`blockWorkOf`), the stop is `effort at the start + limit`, and the presolve limit is `work_limit / 26` |
| stop flag of the root lanes | read by the same lambda | `LpSolveRequest::interrupt` |
| serial block on a scheduler thread | `hgs_optimize`'s swap (`threads = attached`, `parallel = off` for the call) | `LpThreads::kSerial` for `threads == 1`, `kInherit` otherwise |
| objective update per alternation | `hgs_obj_coeffs` (`changeColsCost(0, n - 1)`) | `aux_lp_set_costs` (`changeColCostsRange`) |
| objective cut: new row, later its right-hand side | `hgs_add_constr`, `hgs_rhs` | `aux_lp_add_constr`, `aux_lp_set_rhs` (the row name is not passed) |
| host column bounds (set-up) | `hgs_lb` / `hgs_ub` setters, `changeColBounds` | the same calls on the block object when made before the first solve, `aux_lp_set_lb` / `aux_lp_set_ub` / `changeColBounds` after it |
| primal simplex for the re-solves | `solver = simplex`, `simplex_strategy = 4` | `LpSettings::method = kPrimalSimplex` through `configure` (the same two options) |
| warm state of the alternate run | `getBasis` / `setBasis(HighsBasis)` | `getBasis` / `setBasis(LpBasis)` (appended rows enter basic, as before) |
| point, objective, primal infeasibility | `getSolution().col_value`, `getObjectiveValue()`, `getInfo().max_primal_infeasibility` | `colValues()`, `objectiveValue()`, `currentSolveState()` |
| run budget (`synthetic_ticks`) | the block work of both objects | `effort()` of the instance |
| status | `hgs_status_or(..., NUMERIC)`; `hgs_optimize` throws on a failed call | `aux_lp_exit_code`, with the native statuses it maps differently taken as before (memory stop, solution limit, objective target, the solver's own interrupt, an LP without columns); a failed call throws; a work stop or interrupt is `TIME_LIMIT` as the clamp's `kInterrupt` was; a clamp hit is the native `kInterrupt` without a stop request, as before |
| `BEERS_PADM_SUBSOLVE_TRACE` | counters of the `Highs` object, the lambda's readings | `HighsLpBackend::nativeWork()` (the same counters, `nativeWorkOf` of its solver object), the readings through `setCallbackChain` while the trace is on; a solve error is traced as before |

The block work accounting (`HighsLpWork::kBlock`) is the PADM clock:
update ticks + build ticks / 64 + 0.25 x scan entries + 26 x presolve units +
0.73 x postsolve units, the constants `padm_reformulation.cpp` held before
(`kBuildTicksPerPolicyTick`, `kPolicyTicksPerScanEntry`,
`kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork`). A MIP or QP
block charges the same expression on its own object
(`HighsLpBackend::blockWorkOf`).

Behaviour is unchanged: the instance is the built-in backend with the block
object's options, the edits reach the same `Highs` calls in the same order,
the clamp stops at the same iteration, every model status maps to the exit
code it mapped to before, and a solve error is traced as before. The one new
path: a request the backend refuses before solving (a capability it lacks; no
block request asks for one) throws, as a failed solver call does.

Unit test: `beers_padm_block` (`TestPadmBlock.cpp`) runs a block and a
reference `Highs` object through every edit above and compares objective,
point and charged work after each solve, bitwise; it also covers a binding
objective cut, a cold clamped first solve whose presolve the clamp stops, a
time limit, a serial block on a scheduler thread, infeasible and unbounded
blocks, and the warm state of the alternate run on a `PadmReformulation`.

With the node-LP engine and `bilevel_node_lp_padm_blocks` on, `make_lp_from`
returns the engine composite over the same backend for a block
(`HighsLpWork::kBlock`), and the block's solves carry `kLpHintAuxiliary`
([PADM blocks](beers_lp.md#padm-blocks)); the bitwise statement above is
the control's off state, which the unit test's solver-object comparisons
select.

## Open questions

1. **`LpBasis` conversion cost.** Resolved in stage 2: node bases are
   stored as `LpBasis` ([Stage 2](#stage-2-node-lp-on-the-interface),
   decision 3).
2. **M7 IPM recovery.** Resolved in stage 2: migrated as a second
   instance ([Stage 2](#stage-2-node-lp-on-the-interface), decision 4).
3. **Interaction with PR #23 and the copied-HEkk engine.** A bilevel-owned
   dual simplex becomes another backend (`kHighsEngine`) behind the same
   interface, with the old draft's epoch and handoff rules. It is not
   scheduled; the hunk audit of the existing simplex divergence remains its
   prerequisite.
4. **Backend defaults on the repair LP and the EF.** Both run with the
   backend's default dual feasibility tolerance (HiGHS 1e-7) and seed
   (Stage 4a, decision 3). This is a strength calibration, not a
   correctness question (stage 4a review):
   - Repair LP: its point is re-certified by `solutionFeasible` before it
     can become an incumbent, and the primal tolerance is already pinned;
     the dual tolerance can only change the repair's quality or whether it
     is lost.
   - EF: `sdAggregateBlock` takes each block row's side by the sign of its
     multiplier (`lo` for `y > 0`, `up` for `y < 0`), so the aggregate is a
     valid inequality for any multipliers, and it refuses the row unless
     every z coefficient cancels to within an absolute 1e-9. Other
     multipliers give a different valid row (or none), never an invalid
     one.
   - Probe: its tolerances already reach every backend through
     `relaxationSettings`.

   A backend whose defaults are looser than HiGHS's moves these sites in
   the safe direction; whether a pin pays in strength on such a backend is
   left to a matched sweep.

Related: [lp_groundwork.md](lp_groundwork.md),
[node_lp_fast_lanes.md](node_lp_fast_lanes.md) (record of removed code),
[root_lp_racing.md](root_lp_racing.md),
[parallel_tree_search.md](parallel_tree_search.md),
[determinism.md](determinism.md),
[solver_options.md](solver_options.md),
[measured_negatives.md](measured_negatives.md).

## Node engine composite

By default the LPs that carry routed hints are a composite: `BeersLpBackend` owns the
Beers LP dual simplex, which answers certain hinted requests, and one
standard backend, the HiGHS adapter `HighsLpBackend`, which answers
everything else. Selection: `createLpSolver(LpNodeEngine)`, from the
solver option `bilevel_simplex_solver` (`lpNodeEngineFromOptions`; CLI
shorthand `--simplex beers-lp | highs`): `beers-lp` (the default) is
`LpNodeEngine::kBeersLp`, `highs` (the built-in HiGHS simplex alone) is
`LpNodeEngine::kNone`. `createRoutedLpSolver(options)` builds the solver of an LP that
carries routed hints and applies `bilevel_node_lp_cleanup_lane` to the
composite's cleanup lane. The MIP builds the composite only for LPs that carry routed hints;
its other interface LPs are built on the backend alone. The composite reaches its standard backend only through
`LpSolverInterface` (the composition surface above): bootstrap (a standard
optimum seeds the engine), the queries the engine does not serve,
and the model, which the engine reads through the zero-copy views. This
section is the interface contract of the routes; the composite's mechanics
(which requests the engine accepts, seeding, the edit log, kept starts, the
effort charge, the report) are in [beers_lp.md](beers_lp.md), the
engine's own contract in [beers_lp_design.md](beers_lp_design.md).

**Contract for callers.**

- **Hints choose, never change, the result.** A request reaches the
  specialised solver only through its hints: `kLpHintBilevelPairTree`
  (pair-tree nodes and their separation re-solves; with `kLpHintBilevelRoot`
  the root LP's re-solves) and `kLpHintComplProbe` go to the node route, `kLpHintBilevelCleanup` (with the class marker
  `kLpHintFaceLp` for the face LP) to the cleanup lane. Which contexts set
  which hint, with their switches, is tabulated in
  [beers_lp.md](beers_lp.md#13-routes-and-selection). Any request the
  route does not take is solved natively; unknown hints are ignored, as for
  every hint.
- **Results.** A routed answer is one of Optimal, ObjectiveCutoff (verified
  Lagrangian bound), Infeasible (verified Farkas ray; `getFarkasRay`
  returns it), IterationLimit, TimeLimit, Interrupted, with a valid basis,
  in the model's objective sense; the result contract is the native one,
  certificates included. A finite cutoff on a maximisation model is still
  refused (`kError`) before any route, as the HiGHS backend refuses it.
- **A decline is unanswered.** When the specialised solver declines, the
  request is returned without an answer: `status = kUnknown`,
  `call_status = kError`, `route = kDeclined`, no primal or dual solution
  (the validity queries are false, the vectors read as zeros of the model's
  size until the next solve), the trivial bound as the objective, the
  declined attempt's pivots as `simplex_iterations`. No other simplex
  re-solves it (until 2026-11-25 the standard solver did, in the same
  `solve()`). The basis the attempt reached is the one the next solve
  starts from. Callers handle the status as any failed solve
  ([beers_lp.md, section 4.6](beers_lp.md#46-decline-the-request-is-returned-unanswered)).
- **Effort.** `effort()` stays in native ticks: native work plus the
  specialised solver's charged work, clamped to the adapter's native ticks
  per iteration ([beers_lp.md](beers_lp.md#48-effort-charge)).
- **Capabilities** are the same with and without the route. Tableau and
  basis queries (`basicHeader`, `basisInverseRow`, `tableauRow`,
  `tableauColumn`) are served from the specialised solver's factor while
  its state is current; it exports no edge weights; raw `Highs` access on
  the standard adapter first synchronises the native state through the
  delegate-owner hook (mutable access drops the specialised solver's state
  and checkpoints).
- **Identity and payload.** The composite's `kind()` is `kBeersLp`, a kind
  for identity and payloads only (`BeersLpBackend::from()` checks it).
  Backend-specific set-up reaches the standard backend through
  `standardSolver()`; the MIP's second instances of "the same backend"
  (the IPM recovery LP, the root race lanes) and the race's lane list use
  `standardSolver()->kind()`: the factory builds for that kind what it
  builds for the relaxation (the composite again, by default, whose engine
  never answers their unhinted solves), as before the composite had a kind
  of its own.
- **State.** The specialised solver's states, checkpoint cache and basis
  tags (in the `LpBasis` payload under `kBeersLp`, `tags[0] <= -2`, which no
  standard backend's own payload uses) are private to the composite. A
  basis forwarded to the standard backend is relabelled with that
  backend's kind, so it keeps the tag in its basis; the MIP's
  `HighsBasis` store keeps `kBeersLp` tags in the same slots as HiGHS
  payloads (`HighsLpBackend::toHighsBasis`) and returns them as `kDefault`;
  the composite reads tags under `kBeersLp` and under its standard
  backend's kind. `clone()` clones the standard backend
  and copies the route switches, never engine state; concurrent instances
  share nothing.

**Neutral surface** (`LpSolverInterface`; every entry has a default, so
other backends behave as before):

| surface | meaning | default (any backend) |
|---|---|---|
| `LpSolveResult::route` | `kStandard`, `kSpecialised` (the hinted solver answered), `kDeclined` (it declined; the request is unanswered) | `kStandard` |
| `routesHints(hints)` | solves carrying all these hints may be answered by a specialised solver (the route is configured on), so a caller may skip a route's bookkeeping | `false` |
| `saveIterateForHints(hints)` | `saveIterate()` held by the solver that answers `hints`; seeds it from the last native optimum if needed | `kWarning`, nothing saved |
| `hintedIterateSaved()` | that checkpoint is still held (edits that invalidate it, raw access or a reload drop it) | `false` |
| `leaveHintedRoute()` | the caller stops hinting; the next solve continues from the standard solver's own iterate (no basis hand-over); a hinted checkpoint stays | no-op |
| `deferDualExport()` | the caller reads the primal values of the last solve and may not read its duals; a lazy backend may postpone the dual export to the first `colDuals()` / `rowDuals()`, which return what an immediate export would have | no-op |
| `keepStart(tag)` | a later `preferStart` may name the state this tag (`LpStartTag`, from the basis) came from; the backend may keep it and may set `tag.holder`, after which the state is released once every copy of the tag is gone | no-op |
| `releaseStart(tag)` | the node that named the state is gone | no-op |
| `preferStart(tag)` | the next node solve may start from the named state if the backend still holds it and judges it the better start; that solve ends the keep | no-op |
| `retainedBytes()` | bytes of solver state retained for later solves (checkpoint caches, kept starts), each shared object once; readable from another thread | `0` |

**Composition surface** (for a composite backend that answers some
solves with a specialised solver over a standard backend it owns; every
entry has a default):

| surface | meaning | default |
|---|---|---|
| `solveDefaults()` | `LpSolveDefaults`: primal and dual tolerance, iteration limit, time limit, add-time drop threshold and LP presolve toggle a solve uses where its request sets none | dual tolerance; the rest unknown / none |
| `resolvedMethod(m)` | the method a solve with `m` runs (`kDefault` resolved) | `m` |
| `reduceModel(time_limit, reduction)`, `expandReduced(...)`, `releaseReduction()` | the backend's LP presolve and postsolve as a service (`kLpCapabilityReduction`): the reduced LP of the current model as an `LpModel` in minimisation form (or the reduction's verdict: infeasible, unbounded or infeasible, time limit), and an optimal primal-dual solution and basis of that LP mapped back to a refined basis and column values of the current model. Nothing is installed and no solver state changes; the caller re-solves from the basis. HiGHS: a presolve component of the backend (`PresolveComponent`, its postsolve stack), with the options of a presolved solve | `kError` |
| `nativeStatusCode(s)` | the backend's raw status code for outcome `s` | `-1` |
| `standardSolver()` | the standard backend of a composite; `HighsLpBackend::from` looks through it | `this` |
| `nativeSolveRequired()` | the next solve must be the backend's own (an armed trace or callback, crossed bounds) | `false` |
| `setDelegateOwner(o)` / `onDelegateEvent(e)` | the composite owning this backend hears of backend-specific option changes, model loads and raw hand-outs of the native solver (`LpDelegateEvent`); for a raw hand-out it may ask for a native re-solve first | no owner / `false` |

The start calls choose starts only: they never change what is optimal,
though on a degenerate LP another start may end at another optimal basis.
`HighsMipSolverData::memoryStop` adds `retainedBytes()` over the workers'
LPs to the open-node estimate it compares with `mip_max_tree_memory`.

**Callers.** The complementarity probe uses the hinted checkpoint for its
pass base and `route` for its engine-side bookkeeping
(`HighsLpRelaxation::beersLpProbe*`; `leaveHintedRoute` has no solver
caller since the wall-mode route guard was removed): probing policy
expressed on the neutral surface, which
on a backend without a route reduces to the native warm chain.
`HighsLpRelaxation::beersLpProbeEnabled` asks the LP's backend
(`routesHints`) before the environment switches, so without the composite
the probe route and its mechanics are off without any environment setting
([inventory](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23)).
The search keeps an `LpStartTag` per open node (`HighsNodeQueue`) and calls
the start functions at branching, queueing, pruning and take-up. No caller
downcasts to control the specialised solver; the remaining
`HighsLpBackend::from()` uses in the MIP layer are the set-up calls listed
above.
The face LP of the branching-point strategy is an `LpSolverInterface` with
no raw-`Highs` path; it gets the MIP's remaining time
and the relaxation's remaining work deadline on every solve.

## Pristine reference

The in-tree HiGHS LP solver is pristine HiGHS 1.15.1 plus work counters,
three correctness fixes and the bilevel/MIP functionality
([untuned_lp_side.md](untuned_lp_side.md)). Pristine 1.15.1 itself is not a
backend; it is built only as the test fixture of the LP agreement tests
(CMake `BEERS_PRISTINE_LP_REFERENCE`).
