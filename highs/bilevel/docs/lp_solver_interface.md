# Solver-neutral LP interface

Status: **stage 5b (2026-10-17).** Headers, `.cpp` bodies of the HiGHS
backend, the optional CPLEX backend (a local, non-distributable build:
[Stage 5a](#stage-5a-cplex-backend)), selectable with the `lp_backend`
option / `--lp-backend` and calibrated
([Stage 5b](#stage-5b-selecting-the-backend)), and `[lp_iface]` unit tests in
[`highs/lp_iface/`](../../lp_iface/). The MIP layer's node LP
(`HighsLpRelaxation`: M1 and the M2-M7 LPs built from it), the
λ-cleanup LP (M11), the certification repair LP (M10) and the SD root
aggregate's probe and EF LPs (M12, M13) run on the interface; every MIP-layer
LP solve does except the out-of-scope M9 (M8, the root race, joined in the
[CPLEX tuning](#root-race-on-the-interface) follow-up). So do the bilevel
auxiliary LPs (B2-B14 and the follower recession check); the KKT MIP (B1) and
PADM (B15/B16) stay on `Highs`. Where the implementation departs from the
briefs below, see [Stage 1 deviations](#stage-1-deviations),
[Stage 2](#stage-2-node-lp-on-the-interface),
[Stage 3](#stage-3-λ-cleanup-lp-on-the-interface),
[Stage 4a](#stage-4a-repair-and-sd-root-lps-on-the-interface),
[Stage 4b](#stage-4b-bilevel-auxiliary-lps-on-the-interface),
[Stage 5a](#stage-5a-cplex-backend) and
[Stage 5b](#stage-5b-selecting-the-backend). This note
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
| M1 node LP (`HighsLpRelaxation::lpsolver`), M2 dive LPs, M5 complementarity LNS, M6 root probing; M3, M4, M7, M10, M12, M13 as they are reached; M11 λ-cleanup; B2-B14, B17-B19 auxiliary LPs | B1 KKT MIP, B15/B16 PADM QP/MIP blocks, Q1 QP phase-1, A1 top-level app model, P1 dead `HPresolve::debug`. M8 root race was HiGHS-specific until the [neutral race](#root-race-on-the-interface); its lanes are now interface instances of the selected backend. M9 analytic centre stays HiGHS-specific (`run_centring` has no neutral meaning). |

## Location

`highs/lp_iface/`, included as `"lp_iface/..."` from the existing
`highs/` include root.

- **Not `highs/bilevel/`.** That tree compiles at C++17 (`highs/CMakeLists.txt`),
  but `highs/mip` builds at C++11 and must include the headers.
- **Not `highs/lp_data/`.** That is upstream's directory. A fork-owned
  directory keeps the upstream diff legible.
- **Not `highs/mip/`.** The bilevel auxiliary LPs are not MIP code.

The headers are C++11 with no templates and `k`-prefixed enumerators. The
neutral layer (`LpSolverTypes`, `LpSolverInterface`) includes only the
standard library and names no HiGHS type, function or option (see
[Neutral types](#neutral-types-and-the-backend-boundary)). CMake, Meson and
Bazel registration is a stage 1 task. Bazel already globs `**/*.h` but
needs `highs/lp_iface/*.cpp`.

The design note sits here, beside [`lp_groundwork.md`](lp_groundwork.md), because every fork
document that covers a shared layer lives in this directory.

| File | Content |
|---|---|
| `LpSolverTypes.h` | `LpIndex`, `LpCount`, `kLpInf`, `kLpInfiniteBound`, `kLpCountInf`; `LpReturn`, `LpSense`, `LpBackendKind`, status, method, toggle, start, threads, basis-status enums; `LpModel`, `LpBasis`, `LpSparseVector`, `LpSettings`, `LpSolveRequest`, `LpSolveResult`; capability and hint bits; name helpers |
| `LpSolverTypes.cpp` | `lpWorseReturn`, `LpModel::consistent` / `clear`, `LpBasis::clear`, `LpSparseVector::setup` / `clear`, the name helpers |
| `LpSolverInterface.h` | Abstract `LpSolverInterface`; declarations of `lpBackendAvailable`, `defaultLpBackend`, `createLpSolver` |
| `LpSolverInterface.cpp` | The non-virtual `solve()` (work-unit conversion, method-limit refusals), the default optional methods, the emulated iterate |
| `LpSolverFactory.cpp` | The selection functions. The only neutral-API translation unit that knows the concrete backends |
| `HighsLpBackend.h` | `HighsLpBackend` (the HiGHS adapter: forwarding, conversions, status mapping, HiGHS-only set-up), `HighsLpBackendConfig`, `HighsLpEntry` |
| `HighsLpBackend.cpp` | The adapter's bodies: forwarding, callback, request apply/restore, conversions, `statusFromHighs`, layout `static_assert`s |
| `PinlpBackend.{h,cpp}` | `PinlpBackend`, the node-engine composite: pinlp over one standard backend (section [Node engine composite](#node-engine-composite)) |
| `PinlpRoute.{h,cpp}`, `PinlpBackendReport.cpp`, `PinNodeState.h`, `PinStartStore.{h,cpp}`, `PinCleanupLane.{h,cpp}`, `PinEditLog.h` | The composite's private node-engine route and cleanup lane (map: [pin_node_lp.md, section 1.2](pin_node_lp.md#12-files-and-classes)); `PinlpBackend.h` holds them behind pointers |
| `LpRouteTally.{h,cpp}` | The process-wide tally of route decisions (diagnostics; the solving report's `LP routes` rows) |
| `CplexLpBackend.h` | `CplexLpBackend` (stage 5a, optional): the CPLEX backend; forward-declares CPLEX's handle types, so it does not include `cplex.h` |
| `CplexLpBackend.cpp` | Its bodies; empty unless `LP_IFACE_HAVE_CPLEX` is defined (CMake `LP_IFACE_CPLEX=ON`), so Bazel's `lp_iface/*.cpp` glob and every default build stay CPLEX-free |
| `cmake/lp-iface-cplex.cmake` | The `LP_IFACE_CPLEX` / `CPLEX_ROOT` options, header and library lookup, `lp_iface_cplex_attach` |

## Contract

| Rule | Detail |
|---|---|
| Object | One resident LP, edited incrementally and re-solved warm. |
| Vocabulary | Only neutral types: models are `LpModel`, the index type is `LpIndex`, the sentinels are `kLpInf` / `kLpCountInf` and `LpReturn` is the call outcome. Nothing in the neutral API names a solver, a solver type or a solver option. |
| Model access | No model *object* is returned. Callers query `numCols`, `numRows`, `numNonzeros`, `objectiveSense`, `objectiveOffset`, `getColCosts`, `getColBounds`, `getRowBounds`, `getColumn`, `getRow`, `getModel`, or read the zero-copy views `colCostData`, `colLowerData`, `colUpperData`, `rowLowerData`, `rowUpperData` and `colwiseMatrixData` (stage 2: the node LP's hot reads). A backend without native arrays keeps a cache for the views (CPLEX: `CPXget*` into it, refreshed after its own edits). |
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
| `kLpInfiniteBound` (`1e20`) | Input threshold: every bound with \|v\| ≥ 1e20 is infinite | HiGHS's `infinite_bound` default and CPLEX's `CPX_INFBOUND` are both 1e20. The HiGHS adapter resets any other `infinite_bound` to 1e20 after passing options (constructor, `passHighsOptions`) and reports `kWarning` (`constructionStatus()` for the constructor) |
| `LpReturn` (`kOk`, `kWarning`, `kError`) | Call outcome | `returnFromHighs(HighsStatus)` |
| `LpSense` | Objective sense | `ObjSense` (`kMinimize = 1`, `kMaximize = -1` there), mapped explicitly |
| `LpBasisStatus` | Basis status | `HighsBasisStatus`: same numbering and size, `static_assert`ed in `HighsLpBackend.cpp`; converted by cast |
| `LpModel` | Column-wise LP: costs, bounds, CSC matrix, sense, offset | `toHighsLp` / `fromHighsLp`. `loadModel(const LpModel&)` copies into a `HighsLp`; `loadModel(LpModel&&)` moves the vectors (index vectors too, when `LpIndex == HighsInt`). Values round-trip exactly (tested) |
| `LpSparseVector` | Dense array plus index list | Filled element-wise from `HVector` (ray, `B^{-1}` rows), or directly by `getReducedRow` |
| `LpBasis` | Statuses plus an opaque payload (`payload_backend`, default `kNone`; `payload_values`; `payload_tags[2]`) whose layout the owning backend defines | `toHighsBasis` / `fromHighsBasis`. HiGHS layout: `payload_values` = `HighsBasis::scattered_dual_edge_weight`, `payload_tags` = {`dse_generation`, `dse_num_col`}. Another backend's payload is ignored |
| `LpStatus` | Solve outcome | `statusFromHighs(HighsModelStatus)`, the table below |

The only solver names in the neutral layer are the `LpBackendKind`
enumerators (`kHiGHS`, `kCplex`) and their strings (`"highs"`,
`"cplex"`): they identify the backends. A check that runs with the stage
validation, case-insensitive since stage 2 and covering CPLEX since stage
5a: `grep -niE 'highs|ekk|synthetic|cplex|cpx'
highs/lp_iface/LpSolverTypes.* highs/lp_iface/LpSolverInterface.*` prints
only the allowed exceptions listed under [Stage 2 validation](#validation)
and [Stage 5a](#stage-5a-cplex-backend).

The HiGHS adapter class may use HiGHS names and types in its own public
methods (`passHighsOptions`, `toHighsBasis`, `loadHighsLp`, `highs()`).

### Status mapping

The mapping lives in each backend (`HighsLpBackend::statusFromHighs`,
`CplexLpBackend::statusFromCplex`), not in the neutral layer.

| `LpStatus` | `HighsModelStatus` | CPLEX `CPXgetstat` |
|---|---|---|
| `kNotSolved` | `kNotset` | 0 (no solution) |
| `kOptimal` | `kOptimal`; `kModelEmpty` whose rows all admit 0 | `CPX_STAT_OPTIMAL` |
| `kInfeasible` | `kInfeasible`; `kModelEmpty` with a row that excludes 0 | `CPX_STAT_INFEASIBLE` |
| `kUnbounded` | `kUnbounded` | `CPX_STAT_UNBOUNDED` |
| `kUnboundedOrInfeasible` | `kUnboundedOrInfeasible` | `CPX_STAT_INForUNBD` (after presolve the backend first re-solves without it, as HiGHS does: stage 5a) |
| `kObjectiveCutoff` | `kObjectiveBound` | `CPX_STAT_ABORT_OBJ_LIM`, `CPX_STAT_ABORT_DUAL_OBJ_LIM`, only when the request set a cutoff and a simplex method stopped (stage 5b); otherwise `kUnknown` |
| `kIterationLimit` | `kIterationLimit` | `CPX_STAT_ABORT_IT_LIM` |
| `kTimeLimit` | `kTimeLimit` | `CPX_STAT_ABORT_TIME_LIM` |
| `kWorkLimit` | `kInterrupt` when the backend's own work stop fired | `CPX_STAT_ABORT_DETTIME_LIM` |
| `kInterrupted` | `kInterrupt` (caller flag or chained callback), `kHighsInterrupt` | `CPX_STAT_ABORT_USER` |
| `kUnknown` | `kUnknown`, `kObjectiveTarget` | `CPX_STAT_OPTIMAL_INFEAS`, `CPX_STAT_NUM_BEST`, `CPX_STAT_FEASIBLE`, `CPX_STAT_ABORT_PRIM_OBJ_LIM`, `CPX_STAT_OPTIMAL_FACE_UNBOUNDED` |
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
| Infinity | `kLpInf` (= `kHighsInf`) | `CPX_INFBOUND = 1e20`; values with \|v\| ≥ 1e20 map to ±inf both ways |
| Row value | activity `a_i x` | `CPXgetslack` gives `rhs - a_i x` for `'L'`, `'G'`, `'E'` and `a_i x - rhs` for `'R'` (verified); activity = `rhs - slack` resp. `rhs + slack`; a free row's activity is computed as `a_i x` (its `rhs` is `1e20`) |
| Duals | `c - A^T y = d` in the model's sense | same (`CPXgetpi`, `CPXgetdj`) |
| Row bounds | `[row_lower, row_upper]` | sense, rhs and rngval. The backend always writes `'R'` with `rhs = lower` and `rngval = upper - lower > 0` (moved by up to a few ulps so that `rhs + rngval == upper` exactly when a double allows it); one-sided rows use `'L'`/`'G'`, equalities `'E'`, free rows `'L'` with `rhs = CPX_INFBOUND`. A bound edit can change the sense (`CPXchgsense` + `CPXchgrhs` + `CPXchgrngval`, each only for the rows where it changes; [CPLEX tuning](#cplex-tuning)). `lower > upper` has no CPLEX form: CPLEX holds an `'E'` row at the snap value (an integer end, else the midpoint), the mirror the true bounds (crossed bounds, below) |
| Row basis status | describes the activity: `kLower` = at `row_lower` | describes the slack (`CPXgetbase` rstat). Fixed map (verified): `'L'`: `CPX_AT_LOWER` ↔ `kUpper`. `'G'`/`'E'`: `CPX_AT_LOWER` ↔ `kLower`. `'R'`: `CPX_AT_LOWER` ↔ `kLower`, `CPX_AT_UPPER` ↔ `kUpper`. A free row (`'L'`, `rhs = 1e20`) nonbasic ↔ `kZero` |
| Column basis status | `kLower`/`kBasic`/`kUpper`/`kZero` | `CPX_AT_LOWER`/`CPX_BASIC`/`CPX_AT_UPPER`/`CPX_FREE_SUPER` |
| Basic header | variable index: `j` for column `j`, `num_col + i` for row `i` (HiGHS `getBasicVariablesArray`) | `CPXgetbhead` returns `-(i+1)` for rows; the backend translates |
| Logical column in `B` | `+e_i`. HEkk's logical carries bounds `[-upper, -lower]`, so its value is `-a_i x` | `+e_i` for `'L'` and `'E'` rows, `-e_i` for `'G'` and `'R'` rows (verified: `CPXbinvrow` against `B`). The backend negates the `B^{-1}` row, the tableau row and the tableau-column entry at every position whose basic variable is a `'G'` or `'R'` logical, so its outputs use `+e_i`. Callers use row activities, never logical values |
| Farkas ray | multipliers `w`: `(w^T A) x ≤ Σ w_i·(w_i>0 ? upper_i : lower_i)` has no solution in the column box. HiGHS: `w = -getDualRaySparse`, entry order kept | `CPXdualfarkas` (`y`: `y^T A x ≥ y^T b` on the rows); `w = -y` (verified on `'G'`/`'L'`, `'R'`/`'G'`, `'R'`/`'E'` pairs), nonzeros in index order |
| Basis payload | opaque `LpBasis` payload; HiGHS: scattered DSE weights plus {`dse_generation`, `dse_num_col`} | `CPXgetdnorms` scattered by variable index (`num_col + num_row` values, 0 for nonbasic) plus {`num_col`, `num_row`}; `setBasis` hands it to `CPXcopydnorms` |

Stage 5a verified every CPLEX entry of this table by fixture tests
(open question 1, resolved).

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
| `kLpCapabilityBasisEdgeWeights` | Payload ignored; weights recomputed after `setBasis` | Performance only |
| `kLpCapabilityPrimalStart` (stage 4b) | `setPrimalStart` returns `kWarning` and does nothing; the solve starts as it would | A start hint changes the path, never the result contract |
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
  (tested bitwise against the raw tick clamp on gas11, stage 4b). CPLEX's
  dettime counts everything, which is stricter.
- **CPLEX.** Native effort is the accumulated `CPXgetdettime` delta around
  each call. The per-solve limit is `CPX_PARAM_DETTILIM = stop - now`.
  `nativeEffortPerUnit()` is a calibration constant: CPLEX deterministic
  ticks per HEkk tick, fitted on matched LP solves. Stage 5b set it to
  **3.2e-6** (`CplexLpBackend::dettimePerWorkUnit()`), one constant for
  every method; the data, the spread and CPLEX's uncounted-by-HiGHS
  start-up work are in [Stage 5b](#calibration-of-the-work-unit). Re-tuning
  budgets is a separate, later task.
- **Seconds.** The `det_effort.hpp` conversion from units to seconds stays
  with the consumers, on top of units.

## Termination hook

| Source | Neutral | HiGHS backend | CPLEX backend |
|---|---|---|---|
| Work | `work_limit`, `work_deadline` | One `kCallbackSimplexInterrupt` callback that the backend owns: `user_interrupt = cumulativeSyntheticTick() > stop`. This is today's clamp predicate, so the stop iteration is the same | `CPX_PARAM_DETTILIM` |
| Wall | `time_limit` | `setTimeLimitFast(getRunTime() + limit)`, restored afterwards | `CPX_PARAM_TILIM` (already per call) |
| External | `interrupt` (`const std::atomic<bool>*`) | polled in the same callback; `kCallbackIpmInterrupt` started too when a flag or a callback chain is set (the work stop is simplex-only) | `CPXsetterminate` on a backend-owned `volatile int`; a preset flag is copied in before the call, a later one by an LP callback that polls the atomic (stage 5a, open question 2) |
| HiGHS-only chain | `HighsLpBackend::setCallbackChain` | called after the backend's checks with the original arguments. Root racing chains here instead of calling `Highs::setCallback` | n/a |

The backend owns the `Highs` callback slot. Nobody else may call
`setCallback` on a wrapped `Highs`.

## Threads

`LpSettings::threads` is applied at solve time, because an instance can be
built on one thread and solved on another.

| Policy | HiGHS | CPLEX | HiGHS upstream |
|---|---|---|---|
| `kInherit` | touch nothing (the node LP keeps its configured options) | the instance's own setting: one thread from construction (stage 5b; CPLEX's default 0 would be its automatic count), whatever `LpSettings::parallel` says (`LpIfaceCplexThreadPolicy`) | `threads` = the size of the pristine scheduler already on the calling thread, else 1; `parallel` as configured. Upstream's default `threads = 0` would start an automatic-width scheduler on each thread's first solve and refuse every later `threads = 1` LP there |
| `kSerial` | `threads = auxiliarySolveThreads()` (`mip/HighsAuxiliarySolve.h`), `parallel = off`: the former `runAuxiliary`, deleted in stage 4a | `CPX_PARAM_THREADS = 1` | as `kInherit`, plus `parallel = off` |
| `kFixed` | `threads = num_threads`. Invalid on a scheduler thread of another size | `CPX_PARAM_THREADS = num_threads` | `threads = num_threads`. Invalid on a thread whose pristine scheduler has another size |

Neither CPLEX nor the upstream plugin can see the fork's scheduler, so
`kInherit` there never means the backend's automatic count: an LP owner
on a `-j N` worker (the node LP) then runs one thread per worker, as the
tuned backend's serial node simplex does. An owner that wants more threads
names them with `kFixed`.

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
| Hints (`LpSolveRequest::hints`) | Neutral performance hints. `kLpHintNodeResolve` maps to `optimizeLpNodeResolve`; `kLpHintBilevelPairTree`, `kLpHintComplProbe`, `kLpHintBilevelCleanup` and `kLpHintFaceLp` mark the solve classes a backend may route to a specialised solver ([below](#independent-node-engine-inside-the-highs-backend)) | Never change the result contract; unknown hints are ignored |
| Hinted-route surface | `LpSolveResult::route`, `routesHints`, `saveIterateForHints`, `hintedIterateSaved`, `leaveHintedRoute`, `deferDualExport`, the start calls, `retainedBytes` ([below](#independent-node-engine-inside-the-highs-backend)) | Neutral, with defaults for backends without a route; never a downcast |
| HiGHS set-up on `HighsLpBackend` | `HighsLpBackendConfig` (entry `kRun`/`kOptimizeLp`, options, profiling, barrier solver string), `setEntry`, `setBarrierSolver`, `passHighsOptions`, `setHighsOptionValue` (one HiGHS option; `infinite_bound` refused), `setProfiling`, `initializeSingleThreadedProfiling`, `setCallbackChain`, the frozen-randvec guard (`sampleNodeResolveIterations`), the node-LP trace hook (`setNodeLpTrace`), `loadHighsLp`; the static load helper `loadHighsLpInto` (stage 4a: `loadHighsLp` on this adapter, `fromHighsLp` + `loadModel` on any other backend); the static conversions (`fromHighsLp`, `toHighsLp`, `fromHighsBasis`, `toHighsBasis`) | May stay permanently. Used at set-up time, for performance-only latches, or as performance-only tuning toggled around a single solve (stage 4b: the dual-vertex search's `simplex_scale_strategy` for its presolved dual start), restored afterwards. Must never change what a solve means. Fast setters (`setObjectiveBoundFast`, `setTimeLimitFast`, `setSolverFast`) and the carry options are *implementation* of request fields or config, not API |
| Raw solver `HighsLpBackend::highs()` | The underlying `Highs` | Allowed only for (a) out-of-scope features (M9; M8 until the [neutral race](#root-race-on-the-interface)) and (b) not-yet-migrated code during stages 2-4. Each cast that leads to it carries `LPIFACE-HATCH(<site id>): <reason>`, handles a `nullptr` from `from()`, and reports mutations with `notifyExternalChange()`. The tagged-cast count is tracked per stage and must fall: a newly migrated feature with a neutral meaning gets a neutral form (as the primal start did in stage 4b), never a new hatch. Since stage 4b the count was 1 (M8); since the [CPLEX tuning](#cplex-tuning) branch's neutral root race it is 0 |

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
  structure, basis or option changes. `notifyExternalChange` is how code
  that used the raw solver reports those changes.

## Call mapping

| Interface | HiGHS (`HighsLpBackend`) | CPLEX |
|---|---|---|
| construct / `clone` | `Highs`; `output_flag=false`, `passOptions`, `passModel`, `setBasis` | `CPXopenCPLEX` + `CPXcreateprob`; `clone`: a new environment, the changed parameters (`CPXgetchgparam`), `getModel` + `loadModel`, `getBasis` + `setBasis` |
| `configure` | `setOptionValue` (tolerances, `random_seed`, `output_flag`, `presolve`, `solver`/`simplex_strategy`, `simplex_iteration_limit`, `parallel` on/off; `LpThreads::kSerial` sets `parallel = off` at each solve regardless) | `CPXsetdblparam`/`CPXsetintparam`/`CPXsetlongparam`: `EPRHS`, `EPOPT`, `RANDOMSEED`, `SCRIND`, `PREIND`, `ITLIM`; `parallel = kOff` -> `CPX_PARAM_THREADS = 1` unless a `kSerial`/`kFixed` policy sets the threads. The method is not written to `LPMETHOD`: it is stored and dispatched per solve (`solve` row) |
| `loadModel` | `toHighsLp` + `passModel(HighsLp)` | `CPXcopylp` (+ `CPXchgobjoffset`) |
| model queries | `getLp()` fields; `getColumn` / `getRow` from the stored matrix in either orientation | sizes, sense, offset, costs and bounds from the backend's mirror (stage 5a); `CPXgetcols` / `CPXgetrows`, `CPXgetnumnz`; `notifyExternalChange` re-reads the mirror with `CPXgetobj`, `CPXgetlb` / `CPXgetub`, `CPXgetrhs` + `CPXgetsense` + `CPXgetrngval` |
| `changeObjectiveSense` / `Offset` | `changeObjectiveSense` / `changeObjectiveOffset` | `CPXchgobjsen` / `CPXchgobjoffset` |
| `changeColCosts[Range]` | `changeColsCost(set)` / `(from,to)` | `CPXchgobj` |
| `changeColBounds[Range]` | `changeColsBounds(set)` / `(from,to)` | `CPXchgbds` (`'L'`,`'U'`) |
| `changeRowBounds[Range]` | `changeRowsBounds(set)` / `(from,to)` | `CPXchgsense` + `CPXchgrhs` + `CPXchgrngval`, each on the rows where that part changes |
| `changeCoefficient` | `changeCoeff` | `CPXchgcoef` |
| `addRows` / `addCols` | `addRows` / `addCols` | `CPXaddrows` / `CPXaddcols` |
| `deleteRowsRange` / `Mask` | `deleteRows(from,to)` / `deleteRows(mask)` | `CPXdelrows` / `CPXdelsetrows` (same in/out mask contract) |
| `deleteColsRange` / `Mask` | `deleteCols(from,to)` / `deleteCols(mask)` | `CPXdelcols` / `CPXdelsetcols` |
| `getBasis` / `setBasis` | `getBasis` / `setBasis` with `alien = !exact`, payload ↔ DSE fields | `CPXgetbase` / `CPXcopybase` (+ `CPXgetdnorms` / `CPXcopydnorms`) |
| `basisValid` | `getBasis().valid` | `CPXgetbase` succeeds (CPLEX keeps its basis across edits; `CPXsolninfo` reports none after one) and no `clearSolverState` / `setPrimalStart` since |
| `clearSolverState`, `kCold` | `clearSolver` | `CPX_PARAM_ADVIND = 0` for the next solve |
| `solve` | `run` or `optimizeLp` / `optimizeLpNodeResolve` per `HighsLpEntry` and hint | `CPXlpopt` (`kDefault`), `CPXdualopt`, `CPXprimopt`, `CPXhybbaropt` (barrier; its argument is the crossover: `CPXbaropt` never crosses over) |
| limits | `setTimeLimitFast`, `setObjectiveBoundFast`, `simplex_iteration_limit`, `ipm_iteration_limit`, callback | `TILIM`, `DETTILIM`, `ITLIM`, `BARITLIM`, `OBJULIM` (minimisation only, as on HiGHS), `CPXsetterminate` + LP callback |
| status, objective | `getModelStatus`, `getInfo()` | `CPXgetstat`, `CPXgetobjval`, `CPXsolninfo` |
| infeasibility maxima | `info.max_primal/dual_infeasibility` | optimal basic solution: computed from the vectors and the basis; otherwise `CPXgetdblquality` (`CPX_MAX_PRIMAL_INFEAS`, `CPX_MAX_DUAL_INFEAS`) |
| iterations | `info.simplex/ipm/crossover_iteration_count` | `CPXgetitcnt`, `CPXgetbaritcnt`, `CPXgetcrossp*cnt` + `CPXgetcrossd*cnt` |
| vectors | `getSolution()` fields | `CPXgetx`, `CPXgetdj`, `CPXgetslack` (activity derived), `CPXgetpi` |
| `effort` | `cumulativeSyntheticTick()` / 1.0 | Σ `CPXgetdettime` deltas / calibration |
| `getFarkasRay` | `getDualRaySparse`, negated | `CPXdualfarkas` |
| `hasFactorization` | `hasInvert` | `CPXgetbhead` succeeds (lost on row-bound, basic-coefficient and structural edits and `setBasis`) |
| `basicHeader` | `getBasicVariablesArray` | `CPXgetbhead`, translated |
| `basisInverseRow` | `getBasisInverseRowSparse` | `CPXbinvrow` |
| `tableauRow` / `tableauColumn` | `getReducedRow` / `getReducedColumn` | `CPXbinvarow` / `CPXbinvacol` |
| `dualEdgeWeights` | `getDualEdgeWeights` | `CPXgetdnorms` |
| `setPrimalStart` | `setSolution` (column values only; `basisForSolution` crashes the next solve's basis) | `CPXcopystart` (primal values, no basis) |
| `saveIterate` / `restoreIterate` | `putIterate` / `getIterate` | not declared: the base emulation, whose `LpBasis` carries the `CPXgetdnorms` payload |
| concrete-class access | `HighsLpBackend::from()`, `highs()` | the CPLEX backend's own class |

## Selection

`createLpSolver(kind)` returns a fresh, empty instance, or `nullptr` when
the backend is not compiled in (or, for CPLEX, its environment does not
open). `lpBackendAvailable(kCplex)` is true only with the optional target.
`defaultLpBackend()` returns `kHiGHS`. Since stage 5b the HiGHS option
`lp_backend` (`highs` | `cplex` | `highs-upstream`, default `highs`; the
last two only in builds with `-DLP_IFACE_CPLEX=ON` / `-DLP_IFACE_UPSTREAM=ON`)
selects the backend:
`lpBackendFromOptions(const HighsOptions&)` (`HighsLpBackend.h`) reads it
from the options of the model a site serves, so the choice is per solver
instance, not a process-wide setting. The option is validated when set (an
unknown name, or a backend not compiled in, is refused), the bilevel CLI
exposes it as `--lp-backend`, and every site, including the per-site
exceptions, is listed in
[Stage 5b](#stage-5b-selecting-the-backend).

## Stage plan

| Stage | Content | Validation |
|---|---|---|
| 0 | This note and the headers | Headers compile at `-std=c++11` and `-std=c++17` with `-fsyntax-only`; links checked |
| 1 | `.cpp` bodies, HiGHS backend, unit tests, build registration. **No call site changes** | Unit tests (brief below); full `ctest`. A diff check proves nothing outside the new files and build lists changed, so behaviour is bitwise neutral by construction |
| 2 (done: [Stage 2](#stage-2-node-lp-on-the-interface)) | `HighsLpRelaxation` holds `std::unique_ptr<LpSolverInterface>` (M1, M2, M5, M6). Close the 105 `getLpSolver()` leaks with neutral accessors on the relaxation (bounds, costs, basis, solution reads, effort, tableau). Move the frozen-randvec guard into the backend. M8/M9 use the raw solver through a tagged cast. Sites keep their `HighsLp`: they load it with `HighsLpBackend::loadHighsLp` (no copy) or convert with `fromHighsLp`; any `HighsLp`-building helper lives in the adapter or a separate adapter file, never in the neutral layer. Code that reads `getLp()` today switches to the query methods | **Bitwise neutral.** Full CI suite. Node-LP replay digests identical, where the trace tooling (#14) has landed. Default-behaviour control (the eight-instance set used for PR #23, including a `mip-lp` case): identical status, primal/dual bounds, nodes, LP iterations and ticks, at `-j 1` and `-j 2`. Plain-HiGHS `unit_tests` (shared layer). Any difference is a routing bug, not noise |
| 3 (done: [Stage 3](#stage-3-λ-cleanup-lp-on-the-interface)) | λ-cleanup LP (M11) | Bitwise neutral on cleanup-active instances at `-j 1` and `-j 2` (the threads policy replaces `runAuxiliary`); `hbs_*` suite; a gate-fired check that the cleanup ran |
| 4a (done: [Stage 4a](#stage-4a-repair-and-sd-root-lps-on-the-interface)) | The remaining MIP-layer auxiliary LPs: repair LP (M10), SD root probe (M12) and EF (M13); `runAuxiliary` deleted | Bitwise neutral where they fire at `-j 1`; at `-j 2` where the baseline reproduces itself; `[lp_iface]` pattern tests |
| 4b (done: [Stage 4b](#stage-4b-bilevel-auxiliary-lps-on-the-interface); B17-B19 exist only on the packing branches) | Bilevel auxiliary LPs (B2-B14, B17-B19). Port `hgs_aux_lp` / `hgs_optimize` into an `LpSettings` preset; delete the per-site clamp, time-limit and thread code | Per helper: bitwise neutral on an instance where it fires (`--require` its log line); `hbs_*` suite; `mip-lp` A/B. B12's hand pivot also needs a tableau-column regression |
| 5a (done: [Stage 5a](#stage-5a-cplex-backend)) | CPLEX backend as an optional CMake build (`-DLP_IFACE_CPLEX=ON`, `CPLEX_ROOT`); default builds stay CPLEX-free | Conformance: the backend-neutral tests run over every available backend, in a runtime loop. Fixture tests for row-sense, ranged-row, free-row and basis-status round trips, Farkas validity, `B^{-1}B = I` |
| 5b (done: [Stage 5b](#stage-5b-selecting-the-backend)) | `lp_backend` option and `--lp-backend`. `LpHighsShadow` not built (CPLEX has the tableau). Calibration of `nativeEffortPerUnit` (3.2e-6), CPLEX's start-up overshoot under a work limit | Local: status/optimum agreement on the stage 4 control and site sets at `-j 1` and `-j 2`, determinism, replay calibration. Open: a matched-run sweep under the evaluation repo's methodology |

## Stage 1 implementation brief

### Files to create

| File | Content |
|---|---|
| `highs/lp_iface/LpSolverTypes.cpp` | `LpBasis::clear`; `LpSparseVector::setup` (resize `array` to `dim`, zero-filled; `index` to `dim`; `count = 0`) and `clear` (zero `array[index[k]]` for `k < count`, `count = 0`); `lpStatusToString`; `lpBackendName` / `lpBackendFromString` (`"highs"`, `"cplex"`) |
| `highs/lp_iface/LpSolverInterface.cpp` | Constructor and destructor. `solve()`: `stop = min(work_limit < inf ? effort_native_now + work_limit * perUnit : inf, work_deadline < inf ? work_deadline * perUnit : inf)`; `before = nativeEffort()`; `solveNative`; `result.work = (nativeEffort() - before) / perUnit`; store `last_result_`. Default optional methods refuse (`kWarning`, `has_ray = false`, `nullptr`, `false`). Emulated `saveIterate` / `restoreIterate` via `getBasis` / `setBasis`; `dropEmulatedIterate`. Default `notifyExternalChange` drops the emulated iterate on `kLpExternalChangeStructure`. `lpBackendAvailable`, `defaultLpBackend`, `createLpSolver` (`kHiGHS`: `new HighsLpBackend()`; `kCplex`: `nullptr` plus an error string) live in `LpSolverFactory.cpp` |
| `highs/lp_iface/HighsLpBackend.cpp` | See the forwarding table; also `statusFromHighs` per the status table (`kInterrupt` → `kInterrupted`), the type conversions and the layout `static_assert`s |
| `check/TestLpSolverInterface.cpp` | Catch tests tagged `[lp_iface]` |

`effort_native_now` must be read inside `solve()` immediately before
`solveNative`, so a relative limit means "from this solve's start".

Do not add `std::make_unique`, generic lambdas or any C++14 feature: these
translation units compile at C++11.

### Registration

| File | Change |
|---|---|
| `cmake/sources.cmake` | add the four `.cpp` files (with `LpSolverFactory.cpp`) to `highs_sources` and the three `.h` files to `highs_headers` |
| `highs/meson.build` | add the four `.cpp` files to the source list |
| `BUILD.bazel` | add `"highs/lp_iface/*.cpp"` to the `:highs` `srcs` glob (headers are already covered by `**/*.h`) |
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
| `getBasis` | `fromHighsBasis(highs_.getBasis(), basis)`: `valid`; `exact = !alien`; statuses by cast; `payload_backend = kHiGHS`; `payload_values` = weights, `payload_tags` = {`dse_generation`, `dse_num_col`} |
| `setBasis` | `toHighsBasis` into a `HighsBasis` (`alien = !exact`; payload only if `payload_backend == kHiGHS`), then `highs_.setBasis(hb)` |
| `basisValid` / `clearSolverState` | `getBasis().valid` / `clearSolver()` |
| `solveNative` | (Method-limit refusals happen earlier, in the base `solve()`.) 1. **Refuse**: finite cutoff on a maximisation model, or a method/crossover without its capability: `kError`, no side effect. 2. **Apply** (`applyRequest`, inside an RAII scope): for each non-default field, save the old option value and set the new one (`setTimeLimitFast(getRunTime() + limit)`, `setObjectiveBoundFast`, `setOptionValue` for iteration limits, `presolve`, `run_crossover`, `simplex_strategy`, `setSolverFast`). Thread policy: `kSerial` as `runAuxiliary`, `kFixed` sets `threads`; neither is restored. An apply failure returns `kError` here. 3. **Clear**: if `kCold`, `clearSolver()`. 4. **Arm** (`armCallback`): install the one callback lazily; `startCallback(kCallbackSimplexInterrupt)` when a work stop, flag or chain is set, plus `kCallbackIpmInterrupt` when a flag or chain is set. 5. **Run**: start the steady clock; call `run()` or `optimizeLp()`, or `optimizeLpNodeResolve()` with `kOptimizeLp` and `kLpHintNodeResolve`. 6. **fillResult** (below; a failed call reports `kError`, -1 iterations). 7. **Restore** on every exit, exceptions included (the RAII scope): stop the callbacks, restore the overrides, drop the interrupt and work-stop pointers |
| callback body | `fired = cumulativeSyntheticTick() > work_stop_`; `flag = interrupt_ && interrupt_->load(std::memory_order_relaxed)`; `user_interrupt = fired \|\| flag`; record which one fired; then `chain_` if set. Its `user_interrupt` is OR-ed in and counts as `kInterrupted` |
| `fillResult` | status = `statusFromHighs(getModelStatus())`, with `kInterrupt` → `kWorkLimit` if the work stop fired; `native_status`; `objective = info.objective_function_value`; primal/dual status from `info.primal/dual_solution_status`; `basis_valid = info.basis_validity == kBasisValidityValid`; infeasibility maxima; the three iteration counts; seconds |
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
| `LpIfaceStatusMap` | every `HighsModelStatus` from `kMin` to `kMax` maps through `HighsLpBackend::statusFromHighs` as in the table; names are distinct |
| `LpIfaceSelection` | name round trip; unknown name rejected; `kHiGHS` available, `kCplex` not; `createLpSolver(kCplex) == nullptr` with an error; `kind()`; `HighsLpBackend::from()` finds the adapter and maps `nullptr` to `nullptr` |
| `LpIfaceForwardingBitwise` | the same scripted sequence (load, solve, set and range bound edits, cost edits, `addRows`, `deleteRowsMask`, warm re-solve, cold solve, basis round trip) on a raw `Highs` and on `HighsLpBackend`, for each fixture, both entries and three load paths (`LpModel` rvalue, `LpModel` lvalue, `loadHighsLp`): the model queries equal the raw `getLp()`, and `==` on statuses, objective, all four vectors, iteration counts, basis statuses, and `effort() == cumulativeSyntheticTick()` |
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
| `LpIfaceRefusals` | integer column → `kError` from `loadHighsLp` and `fromHighsLp`; inconsistent `LpModel` → `kError`, model untouched; the base default optional methods refuse as specified (test-only subclass calling `LpSolverInterface::` versions) |

### Validation commands

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BILEVEL=ON -DBUILD_TESTING=ON -DALL_TESTS=ON
cmake --build build -j 3
./build/bin/unit_tests "[lp_iface]"   # unit_tests exists only with ALL_TESTS=ON (FAST_BUILD is the default)
# each case alone too: a case must not depend on state an earlier case left
for t in $(./build/bin/unit_tests "[lp_iface]" --list-test-names-only | grep LpIface); do
  ./build/bin/unit_tests "$t" || echo "FAILED: $t"; done
grep -nE 'Highs|HEkk|Ekk|kHighs|HighsInt' highs/lp_iface/LpSolverTypes.* \
  highs/lp_iface/LpSolverInterface.*   # must print nothing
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

### Stage 1 deviations

What the implementation does differently from the brief above, and why.

| Brief | Implementation | Reason |
|---|---|---|
| `solveNative`: 1. `kCold` clear, 2. refusals, 3. apply | Refuse, apply, then the `kCold` clear | A refused request, or one whose options fail to apply, then leaves the basis alone |
| Callback started for a work stop, flag or chain; stopped "when none is" at the next solve | Started as specified, plus `kCallbackIpmInterrupt` when a flag or a chain is set (as the termination-hook table says); both stopped after every solve | No stale callback stays active for a raw `run()` between interface solves; a chain also sees barrier solves |
| `kInterrupt` → `kWorkLimit` "if the work stop fired" | `kWorkLimit` only if the work stop fired and neither the flag nor the chain interrupted | A preset flag with an exhausted work limit reports `kInterrupted` (tested) |
| `tableauColumn` via `getReducedColumn(..., &count, index)` | `getReducedColumn(col, array, nullptr, nullptr)`, then the nonzeros listed in position order | Upstream bug: `Highs::basisSolveInterface`'s dense-result branch with an index buffer assigns `solution_num_nz = 0` (the pointer) and then dereferences it. The array is bitwise the raw dense result; the index order is position order, not HVector order. **Superseded in stage 4b** (decision 4): the indexed call, HVector order; the branch is unreachable after `HFactor::ftranCall`'s `reIndex()` |
| `kOptimizeLp` entry needs nothing extra | Requires a profiling target (`HighsLpBackendConfig::profiling`, `setProfiling`, or `initializeSingleThreadedProfiling` on `highs()`) and a task scheduler on the calling thread | `Highs::optimizeLp` sets up neither (`run()` does both): `returnFromSolveLpSimplex` dereferences the profiling target and `HEkk::chooseSimplexStrategyThreads` the scheduler, so a raw `Highs` segfaults the same way. MIP-owned LPs have both. The tests give each instance its own target and call `highs::parallel::initialize_scheduler()` |
| HIGHSINT64 build of the tests | The library cannot be built with `HIGHSINT64`: `highs/bilevel/data/highs_model_ops.h` static_asserts `HighsInt == int` (pre-existing, outside stage 1). `HighsLpBackend::forceIndexConversionForTesting()` runs the conversion branches in a default build instead; the forwarding and tableau tests run both ways. The backend and test sources also pass `-DHIGHSINT64` syntax checks | The conversion code must not stay unexecuted |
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
made by `createLpSolver(defaultLpBackend())`. Every MIP-layer caller reaches
that LP through relaxation accessors; `getLpSolver()` is gone. The copies
built from a relaxation (M2 dive LPs, M5 CLNS, M6 probe LPs and their
parallel workers, the per-worker tree LPs) are `clone()`s. The fresh LPs of
M3 (rounding heuristics) and M4 (HighsSearch's last-resort re-evaluation)
are new relaxations. Swapping in another backend needs no MIP-layer change
except the root race (M8), which refuses itself when `from()` returns
`nullptr`. The stage is a pure refactor: no flag, environment knob or
default changed, so `solver_options.md` is untouched.

### Mapping

| Before (raw `Highs`) | Now |
|---|---|
| `Highs lpsolver` + `applyRelaxationSolverOptions` | factory instance. The neutral part of the block -- log output off, `random_seed`, the primal and dual feasibility tolerances (`mip_feasibility_tolerance` and a tenth of it) -- is `relaxationSettings()`, applied with `configure()` on every backend. The HiGHS tuning (scaling, pricing, edge weights, cost perturbation, carries, frozen tie-break vectors) goes through `HighsLpBackend::from()` at construction (`applyRelaxationTuning`, `setHighsOptionValue`), with the `kOptimizeLp` entry and the barrier solver `mip_lp_solver` names. HiGHS ends up with the same option values |
| copy constructor recipe | `clone()` (the same recipe, unconditional); the relaxation copies its sticky request state, not the callback (a copied `Highs` had none either) |
| `passModel(HighsLp)` in `loadModel` | `HighsLpBackend::loadHighsLp` (no copy); `fromHighsLp` + `loadModel` on other backends |
| `setTimeLimitFast(max(getRunTime() + left, 0))` per `run()` | `LpSolveRequest::time_limit = max(left, 0)` per solve; the backend sets `max(getRunTime() + limit, 0)` |
| `setObjectiveBoundFast` (sticky) | `objective_cutoff` of every request (relaxation member) |
| `simplex_iteration_limit` (sticky) | `LpSettings::iteration_limit` via `configure()` |
| `presolve`, `output_flag` (sticky) | `LpSettings::presolve` / `output` via `configure()` |
| `simplex_strategy` (pump, M4, recovery) | `LpSettings::method` (sticky) and the variant in every simplex request; the cold zero-cost root primal is per request |
| `setSolverFast(simplex/ipx/hipo)` per solve | the request's method (`kDualSimplex` / `kPrimalSimplex` / `kBarrier`) |
| `optimizeLp` / `optimizeLpNodeResolve` | `solve()`; `kLpHintNodeResolve` on fast-lane node re-solves |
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
| frozen-randvec guard in the relaxation | `HighsLpBackend::sampleNodeResolveIterations` (decision 5) |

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
   `HighsLp` before as well. A CPLEX backend keeps caches behind the views.
2. **Live state next to the snapshot.** Code outside `run()` read
   `getInfo()` / `getModelStatus()` after edits, when HiGHS had already
   invalidated them (an aged-out cut then skips aging, a probe re-solves).
   `currentSolveState()` reports the backend's live state, so those reads
   keep their meaning; `lastResult()` stays the snapshot.
3. **Node bases are `LpBasis` (open question 5).** Measured on the control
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
   other backend (a `kHiGHS` payload is ignored there).
4. **M7 runs through the interface (open question 6).** The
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
5. **The frozen-randvec guard lives in the HiGHS backend.** Window,
   threshold and latch moved unchanged into `HighsLpBackend`; the
   relaxation reports each warm node re-solve's iteration count through
   `sampleNodeResolveIterations` (a performance-only latch reached by
   `from()`). The sample is the relaxation's, not the backend's own count:
   at the root it includes credited work (a race's discarded dual, the SD
   probe's cold solve) that only the relaxation knows, and dropping it
   changes when the guard trips.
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
are `Highs`'s own arrays. A backend without native arrays (CPLEX) serves
them from caches it owns. The contract every backend keeps:

| Topic | Rule |
|---|---|
| Availability | All six are required core: the node LP reads bounds, costs and A only through them and has no fallback. `colwiseMatrixData` returns false only on a backend failure (HiGHS serves a converted copy should its matrix ever be row-wise). |
| Lifetime | A pointer is valid until the next mutating call on the same instance: any edit, `addRows`/`addCols`/`delete*`, `loadModel`, `setBasis`, `clearSolverState`, `configure`, `restoreIterate`, and `solve()`. A solve counts because HiGHS may rewrite bounds in it (`infeasibleBoundsOk`) and a backend may refresh its caches there. Callers re-read after any of these (the relaxation takes its views per use and never across an edit). |
| Content | The model as the backend holds it now, including any change the backend made itself during a solve; equal, value for value, to `getColCosts`, `getColBounds`, `getRowBounds` and `getColumn` (`LpIfaceConformanceViews`). |
| Infinity | An infinite bound reads `+-kLpInf`, never `+-1e20` or the backend's own sentinel (CPLEX's `+-CPX_INFBOUND` maps to `+-kLpInf`). Input bounds with \|v\| >= `kLpInfiniteBound` are infinite. |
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
| construction: `setEntry(kOptimizeLp)`, `setBarrierSolver` (HiPO or IPX), `applyRelaxationTuning` | HiGHS set-up (solve entry, which barrier code, simplex tuning) |
| `setProfiling`, `setSingleThreadedProfiling` | HiGHS set-up (profiling target `optimizeLp` dereferences) |
| `loadModel`: `loadHighsLp` | load path (no copy); `fromHighsLp` + `loadModel` elsewhere |
| `disablePrimalBoundPerturbation` | HiGHS tuning, path and performance only |
| run(): `sampleNodeResolveIterations` | performance-only latch |
| M7: `setProfiling`, `setEntry`, `setBarrierSolver` | HiGHS set-up of the recovery instance |
| `rootRaceEligible`: `from() != nullptr` | refuses the HiGHS-only race on other backends |
| `exportLp`, `getBasis`/`setBasis` (HighsBasis forms), `toLpBasis`, `loadModel` fallback | static conversions `toHighsLp`, `toHighsBasis`, `fromHighsBasis`, `fromHighsLp` (no instance) |

### Deviations

| Plan | Implementation | Reason |
|---|---|---|
| Callers switch to the query methods | Zero-copy views for bounds, costs and A (decision 1); `getModel` for full copies | Hot paths |
| Interface as stage 1 left it | Added: `numNonzeros`, the five `*Data` views, `colwiseMatrixData`, `getModel`, `colBasisStatus` / `rowBasisStatus`, `currentSolveState`, `mutableColValues` / `mutableColDuals`, `basisInverseRowDense`, `tableauRowDense`, `dualFeasibilityTolerance`, `LpSettings::iteration_limit` and `LpSettings::parallel`; changed: an unknown infeasibility is always `+kLpInf`, `kModelEmpty` is decided from the row bounds, a time limit <= 0 stops at once; backend set-up `setHighsOptionValue`, `initializeSingleThreadedProfiling`, `setBarrierSolver`, `sampleNodeResolveIterations` | Each replaces a raw read or write the MIP layer made; all are neutral concepts (the dense rows exist because HiGHS's dense and sparse B^{-1} kernels differ in the last bits, and the cuts used the dense ones) |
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
| frozen-randvec guard trips | 17 | 7 |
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

Tests: full `ctest` (280, including `unit_tests_all`), `ctest -R hbs`
(112), and each `[lp_iface]` case on its own (31).

Neutrality check (case-insensitive since stage 2):

```bash
grep -niE 'highs|ekk|synthetic' highs/lp_iface/LpSolverTypes.* \
  highs/lp_iface/LpSolverInterface.*
```

The only allowed hits are:

| Hit | Where |
|---|---|
| the design-note path `highs/bilevel/docs/lp_solver_interface.md` | file headers of `LpSolverTypes.h` and `LpSolverInterface.h` |
| the enumerator `LpBackendKind::kHiGHS` | `LpSolverTypes.h` (declaration), `LpSolverTypes.cpp` (`lpBackendName`, `lpBackendFromString`) |
| its name string `"highs"` | `LpSolverTypes.cpp` (`lpBackendName`, `lpBackendFromString`) |

Anything else is a defect: backend examples belong in `HighsLpBackend.h`.

## Stage 3: λ-cleanup LP on the interface

`HighsLambdaCleanupWorker` (`mip/HighsLambdaCleanup.{h,cpp}`) owns its LP
as `std::unique_ptr<LpSolverInterface>`, made by
`createLpSolver(defaultLpBackend())`. Both of its programs go through it:
`run()` (pair-branching cleanup, on the tree search's, the root overlay's
and the CLNS search's workers) and `repairAtFixedPrimal()` (the
user-solution dual repair, on its own worker). The cleanup code names no
HiGHS option, status or call; a CPLEX backend would serve it unchanged.
No flag, environment knob or default changed, so `solver_options.md` is
untouched.

### Option and call audit

Every write the cleanup made on its raw `Highs`, and where it went:

| Before (raw `Highs`) | Now | Why |
|---|---|---|
| `new Highs()` | `createLpSolver(defaultLpBackend())` | factory |
| `output_flag = false` | `LpSettings::output = kOff` (the backend's silent construction already sets it) | neutral meaning |
| `presolve = off` | `LpSettings::presolve = kOff` | neutral meaning |
| `simplex_iteration_limit = 10000` (`run()`) | `LpSettings::iteration_limit = 10000`, sticky via `configure()` | neutral meaning; every solve uses it |
| `simplex_iteration_limit = cap` or `kHighsIInf` (repair, every call) | `LpSettings::iteration_limit = cap` or `kLpCountInf`, at build (decision 3) | neutral meaning |
| `time_limit = getRunTime() + max(0, remaining)` once per call | `LpSolveRequest::time_limit = max(0, remaining)` on every solve (decision 1) | neutral meaning |
| clamp: `setCallback` + `startCallback(kCallbackSimplexInterrupt)` comparing `cumulativeSyntheticTick()` with `stop_tick` | `LpSolveRequest::work_deadline = stop_tick` while `worker.clamp` (decision 2) | neutral meaning (work limit) |
| `runAuxiliary`: `threads = auxiliarySolveThreads()`, `parallel = off` | `LpSettings::threads = LpThreads::kSerial` | neutral meaning; the backend applies exactly `runAuxiliary`'s two writes at each solve |
| `setProfiling(mipsolver.profiling_)` | `HighsLpBackend::from()->setProfiling` | HiGHS set-up (the profiling target HiGHS's solve dereferences) |
| `simplex_carry_densities`, `simplex_carry_dse_weights = true` | `HighsLpBackend::from()->setHighsOptionValue` | HiGHS tuning with no neutral meaning; performance only |
| `passModel(HighsLp)`, row-wise | `loadModel(LpModel&&)`, column-wise (decision 4) | neutral load |
| `changeColsBounds(0, n-1, ...)`, `changeColsCost(set)`, `changeRowBounds(row, lo, up)` | `changeColBoundsRange`, `changeColCosts`, `changeRowBounds(1, &row, ...)` | one-to-one |
| `clearSolver()` + `runAuxiliary()` | `solve()` with `LpStart::kCold` | request field |
| `getModelStatus()`, `getInfo().simplex_iteration_count`, `run()`'s `HighsStatus` | `LpSolveResult::status`, `simplex_iterations`, `solve()`'s `LpReturn` | neutral result |
| `getSolution().col_value`, `getLp().num_col_` | `colValues()`, `numCols()` | neutral accessors |
| `cumulativeSyntheticTick()` (worker `ticks()`, the clamps' stops) | `effort()`; `HighsLambdaCleanupWorker::lpEffort()` for the current LP | one unit is one tick exactly |

The only `HighsLpBackend` use is the `from()` set-up block in
`buildWorkerLp` (profiling target, the two carry options). It writes no
setting with a neutral meaning.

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
`HBS_LAMBDA_CLEANUP_STATS=1`. The deterministic fields are stage 2's plus
the `[lambda-cleanup]` counters (all but its wall times). The default `-t`
(3600) is finite, so every cleanup solve carries a time limit.

| Check | Result |
|---|---|
| -j 1, 24 runs | identical (status, bounds, nodes, LP iterations, ticks, cleanup counters). Cleanup fired on 16 of the 17 bilevel runs (interdiction40-7 has none): 18,165 calls on enigma-0.5, 9,856 on 2AP05-1, 8,079 on general30 `mip-lp`; cold retries, infeasibility prunes (180 on enigma) and fallbacks included |
| Work clamp binds | eil33-2_0_100: 17 of 42 cleanups stop at the CLNS work deadline, xuLarge500-1: 7 of 140 (both counts drop to 0 with `HBS_DETERMINISTIC=0`, which turns the CLNS clamp off). Identical at -j 1 |
| Repair path | `hbs-test-user-heur child` cases `det` (60 repairs), `flooddet` (64), `flood` (32), `nodebudget` (13), `bogus`, `nodeaccept`: identical repair counters and reports |
| -j 2, two runs per arm | Cleanup runs in both arms on every run where it ran at -j 1 except plusBCPIns (closes at the root at -j 2 in both arms); `error` = 0 throughout. Statuses and objectives agree, except general30 `mip-lp`, a node-limited run whose incumbent varies the same way in the baseline (below) |
| -j 2, self-reproducible baseline | bmilplib_410_10, eil33-2_0_100, general20-4, interKP-100-1-1, interdiction40-7, nexp, plusBCPIns, xuLarge500-1 and the 7 plain MIPs: identical to the candidate, both runs |
| -j 2, bmilplib_410_10 `mip-lp`, 6 runs per arm | both arms vary (the baseline 5 + 1, the candidate 4 + 1 + 1); the modal report is bitwise the same in both |
| -j 2, general30 `mip-lp`, 16 runs per arm (6 here plus the reviewer's 10 + 10, interleaved) | node-limited (30,000 nodes), varies in both arms: the baseline's own -j 2 variation. Primal 300039.914 is the most common value in both arms, and 399808.914 occurs in both (baseline 3 of 16, candidate 4 of 16); cleanup error fallbacks 0 in every run |

Tests: full `ctest` (280), `ctest -R hbs` (112), each `[lp_iface]` case
on its own (32). The new `LpIfaceAuxiliaryPattern` pins the cleanup's
pattern against the raw recipe on a thread of a -j 2 scheduler: a
factory instance with `kSerial`, `presolve` and `output` off, a sticky
iteration limit and the two carries, edited (range costs, one row by the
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
the fresh LP of `HBS_REPAIR_PERSIST=0`, `mip/HighsMipSolverData.cpp`) and
the SD root aggregate's plain-LP probe (M12) and extended-formulation LP
(M13, `mip/HighsSdRootAggregate.cpp`). Each is a
`createLpSolver(defaultLpBackend())` instance; the site code names no HiGHS
option, status or call, so a CPLEX backend would serve all three unchanged.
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
| `new Highs()` | `createLpSolver(defaultLpBackend())` | factory |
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
| `applyRelaxationSolverOptions`, HiGHS part: `simplex_scale_strategy` (and `HIGHS_MIP_LP_NO_SCALING`), `simplex_dual_edge_weight_strategy`, `dual_simplex_cost_perturbation_multiplier`, `simplex_freeze_random_vectors`, `simplex_carry_densities`, `simplex_carry_dse_weights`, `simplex_price_strategy`, `simplex_update_limit` | `HighsLpRelaxation::applyRelaxationTuning` through `from()` | HiGHS tuning with no neutral meaning; path and performance only |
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
   backend through `relaxationSettings`. Whether a second backend needs
   pinned tolerances here is a stage 5 calibration question
   ([open question 8](#open-questions)).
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
   `HighsLpRelaxation::getBasis` does; statuses, validity and the HiGHS DSE
   payload round-trip exactly, and the seed converts it back on install.
8. **`runAuxiliary` is gone.** `mip/HighsAuxiliarySolve.h` keeps only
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
flags (Release, `BUILD_BILEVEL`, `ALL_TESTS`). Candidate: the stage 4a head.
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
| `HBS_REPAIR_PERSIST=0` (the `tmp_lp` path), 6 runs with `-V` | identical; 89 fresh-LP repairs |
| Warm cap forced to bind (both arms patched alike: `kRepairWarmTickFactor` 0.05, floor 0), 4 runs | identical; 4 warm solves stopped at the work cap and redone cold (`cold_redo` up to 3) |
| User-heuristic child cases `det`, `flooddet`, `flood`, `nodebudget`, `bogus`, `nodeaccept` | same verdicts in both arms (wall-time lines aside) |
| -j 2, control set, two runs per arm | the sites fire in both arms on the same runs: 16 `SD root block` rows (11 EF, 3 vacuous gates) in every run, 147-218 repair LPs per sweep; no failed probe, EF or repair solve (`plain probe solve failed`, `EF not solved`, `status=Error` / `no-lp`: 0) and λ-cleanup `error` 0. Statuses and objectives agree on every run except general30 `mip-lp` (below) |
| -j 2, self-reproducible baseline | bmilplib_410_10, eil33-2_0_100, general20-4, interKP-100-1-1, interdiction40-7, nexp, plusBCPIns, xuLarge500-1 and the 7 plain MIPs: identical to the candidate, both runs |
| -j 2, `-V` site set, two runs per arm | per run 9 probe gates, 7 EF solves, 2 vacuous gates and 135-172 `[repair]` lines in both arms; none failed |
| -j 2, general30 `mip-lp`, 10 runs per arm | node-limited (30,000 nodes) and not reproducible in either arm: 8 distinct primal values in the baseline's 10 runs, 9 in the candidate's; 300076.914 and 399808.914 occur in both. The baseline's own -j 2 variation, as in stage 3 |

Tests: full `ctest` (280), `ctest -R hbs` (112), each `[lp_iface]` case on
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
`createLpSolver(defaultLpBackend())` instance: the strategy-cut Kelley LP
(B2), the four Slater LPs (B3-B6), greedy's follower, HPR-seed and dual LPs
(B7-B9, both `BilevelGreedy` instances: `greedy_` and `user_greedy_`), the
rounding polish LP (B10), the dual-vertex search's three LPs (B11-B13), the
user-solution dual completion LP (B14) and the follower recession check's
direction LP (new since the inventory; `follower_unboundedness.cpp`). The
site code names no HiGHS option, status or call, except the documented
HiGHS-only set-up below; a CPLEX backend would serve
every one of them unchanged. B17-B19 (packing price search) and
`kkt_packing_price.cpp` exist only on the packing branches, not here. No flag,
environment knob or default changed; `solver_options.md` changed only where
it named a deleted function (`HBS_GREEDY_CUMULATIVE_CLOCK`'s row).

### The shared preset (`bilevel/data/aux_lp.{h,cpp}`)

`hgs_aux_lp` (deleted) was hgs_init plus `threads`, output, optional
presolve off and an optional absolute `time_limit`; `hgs_optimize` added a
thread swap and `hgs_status` the status mapping. They become:

| Before | Now | Why |
|---|---|---|
| `output_flag`, `log_to_console` = output | `LpSettings::output`; `log_to_console` through `HighsLpBackend::from()` | neutral meaning; console logging is HiGHS's own sink |
| `presolve = off` (or left at `choose`) | `LpSettings::presolve = kOff` (or `kDefault`) | neutral meaning |
| `threads = T`, then `hgs_optimize`'s swap (attached > 1 and `threads == 1`: `threads = attached`, `parallel = off` for the call) | `aux_lp_threads(T)`: `T == 1` -> `LpThreads::kSerial`; otherwise `kFixed` with `num_threads = T` (decision 1) | neutral meaning |
| hgs_init's `simplex_carry_densities`, `simplex_carry_dse_weights`, `simplex_freeze_random_vectors` | `make_aux_lp`, through `from()->setHighsOptionValue` | HiGHS tuning, performance only |
| `time_limit = getRunTime() + remaining` | `LpSolveRequest::time_limit = remaining` | the backend adds `getRunTime()` itself: same value |
| absolute `time_limit = budget` on a persistent instance | `AuxLpLifetimeBudget`: `time_limit = max(0, budget - seconds solved so far)` (decision 2) | keeps what HiGHS's accumulating run clock made of it |
| tick clamp: `setCallback` + `startCallback(kCallbackSimplexInterrupt)`, `stop = cumulativeSyntheticTick() + x` | `LpSolveRequest::work_limit = x` | the backend's stop is `effort() + x * 1.0`, bitwise the old sum; same predicate |
| `cumulativeSyntheticTick()` deltas | `effort()` deltas | one unit is one tick |
| `hgs_status` | `aux_lp_exit_code(LpSolveResult)` | `kWorkLimit` and `kInterrupted` -> `TIME_LIMIT` (the clamp's `kInterrupt` did); `kError` -> `NUMERIC` (decision 6) |
| `hgs_add_var`, `hgs_add_vars`, `hgs_add_constr(s)`, `hgs_lb/ub` setters, `hgs_rhs`, `hgs_obj_coeff(s)`, `hgs_x` | `aux_lp_*` mirrors over `LpSolverInterface` | on HiGHS the same `Highs` calls in the same order (`addCol` is `addCols(1, ...)`, `changeColCost` is `changeColsCost(1, ...)`, the bound setters stay two separate edits); row names are not passed (no numeric effect) |
| `passModel(HighsLp)` | `aux_lp_load` = `HighsLpBackend::loadHighsLpInto` | load path (stage 4a decision 1) |

`hgs_optimize` and `hgs_status` stay, unchanged, for the KKT MIP (B1) and
the PADM blocks (B15/B16), which are out of scope.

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
| B7 greedy follower `foll_`, own async thread | `hgs_aux_lp(1, presolve choose)` then `presolve` on/off per the first-solve mode (sticky); `give_budget`: `time_limit = getRunTime() + budget` (or `budget` with `HBS_GREEDY_CUMULATIVE_CLOCK=0`); optional tick clamp; `setSolution` warm start (opt-in) | `presolve = kOff` configured, the mode's choice as `LpSolveRequest::presolve` per solve; `solve_time_limit()` returns the per-solve limit (`=0`: lifetime reading); `work_limit`; the warm start through `setPrimalStart` when the backend has `kLpCapabilityPrimalStart` (review follow-up; it was a tagged hatch) |
| B8 greedy HPR seed `fc_hpr_` | `hgs_init` + output off + `threads = 1` (no `hgs_aux_lp`, presolve `choose`); `hgs_add_vars` / `hgs_add_constrs` | `aux_lp_settings(1, presolve default)`; `aux_lp_add_vars` / `aux_lp_add_constrs` |
| B9 greedy dual LP `dual_lp_` | `hgs_aux_lp(1, presolve choose)` + `passModel(HighsLp)`; `changeColsBounds(0, n-1)` | loaded; `changeColBoundsRange` |
| B10 rounding polish `polish_`, async | `hgs_aux_lp(1, presolve off, output = HBS_ROUND_DEBUG)` + `passModel`; `time_limit = time_cap` (absolute) per solve | loaded; per-solve `time_cap - polish_secs_` (lifetime reading); `effort()` for `polish_ticks_used()` |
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

Open question 8's argument covers the "defaults" rows: a second backend's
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
     now documents `num_threads = 0` as the backend's automatic count, which
     CPLEX's `CPX_PARAM_THREADS = 0` also means). With `T == 1` the old swap
     applied, so `kSerial`. The recession check used raw `run()` without
     the swap; `kFixed` for every `T` is that.
2. **Lifetime budgets.** Slater (`time_budget` per LP), the rounding polish
   (`time_cap` per solve) and greedy under `HBS_GREEDY_CUMULATIVE_CLOCK=0`
   wrote an ABSOLUTE `time_limit` on a persistent instance. HiGHS reads it
   against the instance's accumulated run clock, so it was a budget over
   every solve of that instance (the pathology greedy's knob documents).
   The per-solve limit that keeps that reading is the budget less the
   seconds the instance has solved for (`LpSolveResult::seconds`, steady
   clock around the backend call, which measures the same span as HiGHS's
   run clock up to microseconds). Only matters when the budget binds:
   `-t 6` on xuLarge500-1 with `HBS_SLATER=row HBS_SLATER_ALPHA_LP=1` stops
   the HPR LP in both arms (at LL row 95 / 89, wall-dependent either way).
   For the polish this preserves a latent bug (known issue 1 below).
3. **Model builders stay on `Highs`.** `ModelBuilder::hpr` writes a `Highs&`
   (B2, B3). Rather than duplicate it, the HPR is built on a `Highs` used as
   a model only and loaded with `aux_lp_load`; a CPLEX backend takes it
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
   amended for this). Scaling does have neutral analogues -- CPLEX
   `CPX_PARAM_SCAIND`, Gurobi `ScaleFlag` -- so a coarse `LpSettings` (or
   request) scaling toggle is a candidate for stage 5, once a second
   backend shows what the common ground is.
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
   `HBS_ROUND_DEBUG` only (polish). `kModelEmpty` cannot occur (every aux
   LP has columns) and is decided from the row bounds anyway.
7. **One new optional capability.** Maximize sense
   (`changeObjectiveSense`), objective replacement (`changeColCosts`,
   `changeColCostsRange`), the tableau and the basis calls were all there.
   The greedy follower's opt-in warm start needed a primal start, which has
   a neutral meaning (a crash hint; CPLEX `CPXcopystart`), so it became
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
| A failed polish `passModel` was ignored (the restore originals then read an empty model) | no polish LP; `run()` returns false, and no later fire retries (as before, the build happens once); the `[round] polish LP not built` line prints under `-V` / `HBS_ROUND_DEBUG` only | not reached |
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
The opt-in follower warm start (`HBS_GREEDY_FOLL_WARMSTART`, off by default,
measured negative, removed in R56; the capability stays in the interface
and its tests without a solver caller), which first went through a tagged
`Highs::setSolution` cast, used the optional capability `kLpCapabilityPrimalStart` /
`setPrimalStart` (decision 7; on HiGHS exactly that `setSolution`, on CPLEX
`CPXcopystart`). Other `HighsLpBackend` uses in `highs/bilevel`, none with a neutral
meaning: `make_aux_lp`'s tuning (`log_to_console`, two carries, frozen
random vectors), DVS's `simplex_scale_strategy`, and the static
`loadHighsLpInto`.

Raw `Highs` left in `highs/bilevel`, none of which solves an LP:

| Where | Why it stays |
|---|---|
| `KktReformulation::model_` (B1) | The KKT MIP: out of scope |
| `PadmReformulation::model_1st_` / `model_2nd_` (B15/B16) | PADM's LP/QP/MIP blocks: out of scope (`hgs_optimize`, `hgs_status_or` unchanged) |
| `KktReformulation::add_strategy_value_root_cuts` `Highs hpr`, `slater::build_slater_hpr_lp` `Highs model` | `ModelBuilder::hpr` output, loaded into the aux LP; never solved |
| `InstanceLoader::mps_model_` | MPS read (`hgs_read` = `readModel`); no solve |
| `solver.cpp` `option_probe` | Resolves `-j` / `--highs-option` thread settings; no model |
| `const Highs&` readers: `gated_network::detect`, `sd_exact::leader_binarization_certified`, `strategy_cuts::family_cut_violation`, the greedy / rounding / DVS constructors, `ModelBuilder` | Read (or build) the KKT model; no solve |

### Validation

Baseline: the stage 4a head (68bb542474) exported and built with the same
flags (Release, `BUILD_BILEVEL`, `ALL_TESTS`). Candidate: the stage 4b head.
Deterministic fields: stage 4a's plus, in `-V` runs, every DVS line
(`[dvs-seeded]`, `[dvs-rootlp]`, `[dvs-nopoint]`: LPs, LP iterations, FTRANs,
moves, ticks, effort; wall fields stripped), `[greedy-sel]`, `[greedy-root]`
(`HBS_FC_DEBUG=1`: seed and whether the HPR LP ran), `[strat-cuts]`,
`[slater]` (counts, bounds and LP counts; times stripped), the `Unboundedness`
row, and the root heuristics table rows without their time column.

Where each site fires (`-j 1`, both arms; the counts are identical):

| Site | Runs and activity |
|---|---|
| B2 Kelley | tree-25_1-3-3_001 (19 cuts), tree-50_3-3-1_003 (12), tree-80_3-3-1_004 (14), rndgraph-50_1-3-3_002 (120) |
| B3-B6 Slater (`HBS_SLATER=row HBS_SLATER_ALPHA_LP=1`) | bmilplib_410_10: 2 screen + 278 aux LPs, 112 of 574 duals covered and tightened, certificate row 112 nonzeros; xuLarge500-1: 2 + 353, 151 of 700, 151 |
| B7 follower LP | every greedy completion row: 2AP05-1/-2/-15, lseu-0.9, T1-6-3, air04-0.1, rndgraph, tree-*, momentum1_0_100, enigma-0.5, interKP-*, ... |
| B8 HPR seed | neos-933966_50_50 with `HBS_GREEDY_COUPLING_GATES_COMPLETION=0` (documented knob; the default gates this coupling-0.3 instance out), `mip_max_nodes=1`: the HPR LP runs twice and wins (`seed=hpr`) |
| B9 dual LP | momentum1_0_100: 1 candidate violates the effective dual box, 1 selected |
| B10 polish | the Polish rows of the same runs (1-2 per run) |
| B11/B12 walk (seeded, root-LP lanes) | 2AP05-2: 1,217 pinned LPs, 316 pivots, 13,575 tableau columns; 2AP05-15: 974 / 150 / 6,201; 2AP05-1: 764 / 330 / 14,438; enigma-0.5: 282 / 249 / 16,486; plusBCPIns_10_7_1: 138 / 134 / 14,969; lseu-0.9: 130 / 112 / 13,152; interKP-100-1-1: 368 / 111 / 10,894; general20-30-20-20-20-8: 1,553 / 85 / 3,725 |
| B12 presolved IPM dual start (`dvs-nopoint`) | satellites2-40_50_50 (reproducible); mine-90-10_50_50 (not: known issue 3) |
| B13 elastic gap LP | mine-90-10_50_50: its `dvs-rootlp` lane runs 490 gap LPs (17 pivots) and is identical in every run of both arms; its `dvs-nopoint` fallback (1,503 more) is not reproducible (known issue 3). No other instance found reaches the feasibility phase (espresso at `-t 15`, the site and control sets), so B13's bitwise claim rests on that lane plus the code argument: `elp_` is `plp_`'s model through `getModel` with the same bound, cost and offset edits, names and annotation residue dropped, and neither reaches an LP solve |
| B14 dual completion | `hbs-test-user-heur` `primal` (completed, certified, injected) and `primaldeadline` on tree-25_1-3-3_001; `user_greedy_` (B7-B9) in `response`, `respopt` (general20-20-10-20-20-4, hp1.dat-100) and `accept` |
| recession check | the direction LP runs ("no improving direction found") on 8 of the 17 control-set bilevel runs (bmilplib_410_10 both modes, general20-4, general30 both modes, interKP-100-1-1, interKP-400-3-1, xuLarge500-1) and on T1-6-3, general20-30-8, xuLarge1000-3; the improving-direction path is `hbs_unit_follower_unboundedness` and `hbs_follower_unboundedness_*` |

| Check | Result |
|---|---|
| -j 1, stage 4a's control set (24 runs, enigma-0.1 as a plain MIP for the pump, two `mip-lp` runs) | identical |
| -j 1, the 17 control-set bilevel runs again with `-V` | identical, every site line included |
| -j 1, 17 site-firing runs (`-V`, `HBS_FC_DEBUG=1`, the knobs above) | identical except mine-90-10_50_50, which varies in both arms (known issue 3; its `dvs-rootlp` line is identical): Kelley rounds and bounds, Slater counts and bounds, greedy selection and seed lines, every DVS line (LPs, LP iterations, FTRANs, moves, ticks, effort), heuristics table rows, reports |
| Slater tolerance pin (separate commit) | the two Slater runs identical again |
| Review follow-ups, -j 1 again on the follow-up head: the 17 site runs plus 4 with `HBS_GREEDY_FOLL_WARMSTART=1` (2AP05-2, lseu-0.9, momentum1, T1-6-3; the start changes the run on lseu and momentum1, so it is live), the 24-run control set, the 12 user-heuristic child cases | identical except mine-90-10_50_50 (known issue 3: only the `dvs-nopoint` iteration count, 82,075 vs 82,073) |
| User-heuristic child cases `det`, `flooddet`, `flood`, `nodebudget`, `bogus`, `nodeaccept`, `primal`, `primaldeadline`, `response`, `respopt` (2), `accept` | same verdicts in both arms (wall-time lines aside), all exit 0 |
| `LpIfaceDualVertexPattern` (new) | the walk's sequence on adlittle and 25fv47 -- statuses, header, every nonbasic column's tableau column (values and order, some not in position order), alien pivot basis, re-solve -- bitwise the raw recipe over 6 moves each |
| -j 2, site and control sets, two runs per arm | every site fires in every run with the same counts as at -j 1 where the run reproduces (Kelley cuts, Slater LP counts, selection, HPR seed, DVS LPs and pivots, polish rows, recession verdicts); no failed or refused solve. Statuses and objectives agree on every run except general30 `mip-lp` (node-limited, varies in both arms as in stages 3/4a) and air04-0.1 (Optimal in all four, primal bounds within the gap tolerance, varies in both arms) |
| -j 2, self-reproducible baseline | 9 of 17 site runs (T1-6-3, momentum1, rndgraph, both Slater runs, tree-*, xuLarge1000-3) and 15 of 24 control runs (stage 4a's eight bilevel runs plus the 7 plain MIPs): identical to the candidate. The other runs differ between the baseline's own two runs, and between the candidate's |

Tests: full `ctest` (280), `ctest -R hbs --no-tests=error` (112), each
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

## Stage 5a: CPLEX backend

`CplexLpBackend` (`lp_iface/CplexLpBackend.{h,cpp}`) implements the
interface on the IBM ILOG CPLEX callable C library (no Concert). It was
written and tested against CPLEX Studio 22.1.2 on arm64 macOS.
`createLpSolver(LpBackendKind::kCplex)` returns it when the build has it;
in stage 5a nothing in the solver selected it (stage 5b added the
`lp_backend` option). The neutral layer did not change in
this stage: no header, type or contract edit was needed (findings at the
end).

### Build and licensing

```bash
cmake -S . -B build-cplex -DCMAKE_BUILD_TYPE=Release -DBUILD_BILEVEL=ON \
  -DBUILD_TESTING=ON -DALL_TESTS=ON \
  -DLP_IFACE_CPLEX=ON -DCPLEX_ROOT=/path/to/CPLEX_Studio2212
cmake --build build-cplex -j 4
./build-cplex/bin/unit_tests "[lp_iface]"
```

| Item | Rule |
|---|---|
| Options | `LP_IFACE_CPLEX` (default `OFF`) and `CPLEX_ROOT` (the Studio root or its `cplex/` directory; both accepted; also read from the `CPLEX_ROOT` environment variable). Defined in `cmake/lp-iface-cplex.cmake`, included by the top-level `CMakeLists.txt` |
| Lookup | `ilcplex/cplex.h` under `<root>/include` or `<root>/cplex/include`; `libcplex.a` under `.../lib/<platform>/static_pic`, platform `arm64_osx`, `x86-64_osx` or `x86-64_linux` (anything else is a configure error). Linked with `pthread`, `m` and `dl`. A `CPLEX_ROOT` (or platform) that differs from the previous configure's drops the cached `CPLEX_INCLUDE_DIR` / `CPLEX_LIBRARY` and looks again; on the first configure, paths passed with `-DCPLEX_INCLUDE_DIR` / `-DCPLEX_LIBRARY` are kept |
| Exported symbols | The shared `libhighs` of an ON build exports CPLEX's C symbols (`CPX*`) besides `CplexLpBackend`; the tests call a few of them through it. A program linking that `libhighs` must not link a second CPLEX copy |
| Targets | `lp_iface_cplex_attach(highs)` adds `CplexLpBackend.cpp` (outside the unity batches), the include path, the library and the private define `LP_IFACE_HAVE_CPLEX`. `unit_tests` gets the define and the include path, not the library (CPLEX lives in `libhighs` once; a second static copy in the test binary would split CPLEX's global state) |
| Default build | No CPLEX code: the `.cpp` is not added, and it compiles to nothing without the define anyway. `nm -g` on the default `libhighs` shows no `CPX`/`Cplex` symbol |
| Meson, Bazel | Untouched and effectively `OFF`: Meson lists its sources explicitly; Bazel's `highs/lp_iface/*.cpp` glob picks the file up, which is empty without the define. Only CMake with `FAST_BUILD=ON` builds the backend (`FAST_BUILD=OFF` is a configure error) |
| Licensing | CPLEX is proprietary. A build with `LP_IFACE_CPLEX=ON` links CPLEX statically into `libhighs`: such binaries are for local use and **must not be distributed**. The option is for local builds only; CI and releases stay `OFF`. A solve needs a valid licence: without one the environment does not open, and `createLpSolver(kCplex)` returns `nullptr` with CPLEX's message (`lpBackendAvailable` reflects only the build) |

`solver_options.md` is unchanged: it owns run-time flags and environment
knobs, and this stage adds neither.

### Mapping

The call-mapping and conventions tables above carry the CPLEX column as
implemented. What the backend adds around them:

| Topic | Implementation |
|---|---|
| Environment | One `CPXENVptr` and one problem per instance, opened in the constructor (`SCRIND` off) and closed in the destructor. `clone()` opens a new environment, copies every non-default parameter (`CPXgetchgparam` + typed get/set), the model (`getModel` + `loadModel`) and the basis with its norms (`getBasis` + `setBasis`); effort starts at 0 |
| Model mirror and views | Costs, column and row bounds (neutral form, `±kLpInf`), sense, offset and each row's CPLEX sense and `rhs`, updated by the backend's own edits after CPLEX accepted them; CPLEX never changes them in a solve. The views and the cost/bound queries read the mirror. `colwiseMatrixData` is a cache filled by one `CPXgetcols` over all columns, dropped on every structural edit and rebuilt on the next call; `getColumn` / `getRow` call `CPXgetcols` / `CPXgetrows` directly (CPLEX's entry order in both). A failed CPLEX edit re-reads the mirror from CPLEX; `notifyExternalChange` does the same for changes made through `env()` / `problem()` |
| Infinity | Input `\|v\| >= 1e20` is infinite and written as `±CPX_INFBOUND`; the mirror holds `±kLpInf` |
| Edits | `CPXchgobj`, `CPXchgbds` (`'L'` and `'U'` per column), `CPXchgsense` + `CPXchgrhs` + `CPXchgrngval` for rows (only the parts that change), `CPXchgcoef`, `CPXaddrows` (+ `CPXchgrngval` for new ranged rows), `CPXaddcols`, `CPXdelrows` / `CPXdelsetrows`, `CPXdelcols` / `CPXdelsetcols` (the mask contract is CPLEX's own), `CPXchgobjsen`, `CPXchgobjoffset`; `loadModel` is `CPXcopylp` + `CPXchgobjoffset` |
| Basis | `CPXgetbase` / `CPXcopybase`, statuses per the conventions table; read lazily into a cache that every mutating call drops, so `colBasisStatus` / `rowBasisStatus` cost O(1) after the first. CPLEX keeps its basis across bound, cost and structural edits (`CPXgetbase` succeeds; new rows' logicals basic), as HiGHS does. `setBasis` maps `kNonbasic`/`kZero` to the finite bound (or `CPX_FREE_SUPER` for a free column), an infinite `kLower`/`kUpper` likewise, and repairs the number of basic variables (logicals in, last basic columns out); CPLEX repairs singularity at the solve |
| `clearSolverState`, `kCold` | CPLEX has no call that drops its basis: the next solve runs with `CPX_PARAM_ADVIND = 0`, and `basisValid()` is false until then |
| Solve | Refusals first (finite cutoff on a maximisation model, a method or crossover without its capability). Thread policy: `kSerial` sets `CPX_PARAM_THREADS = 1`, `kFixed` sets `num_threads` (0 = CPLEX's automatic count), not restored. Per-request parameters are saved and restored around the call: `TILIM = max(limit, 0)`, `DETTILIM = stop - effort`, `ITLIM`, `BARITLIM`, `OBJULIM` (the cutoff, minimisation), `PREIND`, `ADVIND = 0` for `kCold` or after `clearSolverState`. Method: `kDualSimplex` `CPXdualopt`, `kPrimalSimplex` `CPXprimopt`, `kBarrier` `CPXhybbaropt` with the crossover as its argument (`kOn` automatic, `kOff` none, `kDefault` from `CPX_PARAM_BARCROSSALG`: `-1` none, else that algorithm; CPLEX's default crosses over, like HiGHS's), `kDefault` `CPXlpopt` |
| Presolve's `INForUNBD` | When presolve was on and the result is `CPX_STAT_INForUNBD`, the original LP is re-solved by primal simplex without presolve under the remaining limits (time, work and iterations: the iteration limit in force less the first call's), as HiGHS does; iterations and effort cover both calls |
| Results | Fetched once per solve: `CPXgetx`, `CPXgetslack` (activities per the conventions table), `CPXgetpi`, `CPXgetdj`, `CPXgetobjval` (includes the offset), `CPXsolninfo` (solution statuses; `basis_valid` = `CPX_BASIC_SOLN`), the infeasibility maxima (computed from the vectors and the basis for an optimal basic solution, else `CPXgetdblquality` `CPX_MAX_PRIMAL_INFEAS` / `CPX_MAX_DUAL_INFEAS`, unscaled), `CPXgetitcnt`, `CPXgetbaritcnt`, the four crossover counts. Edits clear `primalValuesValid` / `dualValuesValid`; the vectors stay |
| Call outcome | As HiGHS: `kWarning` for a stop short of a verdict (time, iteration or work limit, interrupt, `kUnknown`, `kUnboundedOrInfeasible`), `kOk` for optimal, infeasible, unbounded and cutoff |
| `currentSolveState` | `CPXgetstat` live; CPLEX discards its solution on any edit, so after one it reports `kNotSolved` with `kWarning` |
| Tableau | `CPXgetbhead` (cached; `-(i+1)` becomes `num_col + i`), `CPXbinvrow`, `CPXbinvarow`, `CPXbinvacol`, each sign-corrected per position; nonzeros listed in index order. A given `binv_row` is checked for its dimension and not used |
| Configure | Tolerances `EPRHS` / `EPOPT`, clamped to CPLEX's `[1e-9, 1e-1]` (`kWarning` when clamped); `RANDOMSEED`; `SCRIND`; `PREIND`; sticky `ITLIM`; `parallel` off sets `THREADS` to 1, on leaves it (CPLEX's automatic count 0 would be every core: more threads only through `kFixed`); a `kSerial`/`kFixed` policy sets it at every solve. Every instance starts at `THREADS = 1`, and clones copy it (`LpIfaceCplexThreadPolicy`); the method is applied per solve; `kFirstOrder` is `kError` |

### Verified conventions

Each was first probed against CPLEX directly, then pinned by a test that
runs in the CPLEX build:

| Convention | Result | Test |
|---|---|---|
| `'R'` row basis status | `CPX_AT_LOWER` = activity at `rhs` = `row_lower` (`kLower`); `CPX_AT_UPPER` = `row_upper` (`kUpper`) | `LpIfaceCplexBasisConventions` (raw `CPXgetbase`), `LpIfaceConformanceDualSigns` |
| `'L'` / `'G'` / `'E'` nonbasic | `CPX_AT_LOWER` is `kUpper` / `kLower` / `kLower` | `LpIfaceCplexBasisConventions`, `LpIfaceConformanceBasisRoundTrip` (cross-backend) |
| Free row | `'L'` with `rhs = 1e20`; nonbasic reads `kZero`; activity `a_i x` | `LpIfaceCplexBasisConventions`, `LpIfaceConformanceSolve` |
| Slack value | `rhs - a_i x` (`'L'`, `'G'`, `'E'`), `a_i x - rhs` (`'R'`) | `LpIfaceConformanceDualSigns` (row values equal HiGHS's to 1e-9) |
| Logical in `B` | `+e_i` for `'L'`, `'E'` (also a free `'L'`); `-e_i` for `'G'`, `'R'`; outputs sign-corrected | `LpIfaceConformanceTableau` (`B^{-1}B = I` with basic `'G'`, free and `'R'` logicals) |
| Duals | `c - A^T y = d` in the model's sense for both senses, same values as HiGHS | `LpIfaceConformanceDualSigns` |
| Farkas | `w = -y` of `CPXdualfarkas` | `LpIfaceConformanceFarkas` (`'G'`/`'L'`, `'R'`/`'G'`, `'R'`/`'E'`, ranged fixture) |
| Dual norms | `CPXgetdnorms` lists them in `CPXgetbhead` order | `dualEdgeWeights` refuses any other order; `LpIfaceConformanceTableau` |
| Ranged row upper | `rhs + rngval == upper` exactly when a double allows it, else within an ulp (for example `[-5.3, -0.7]`) | `LpIfaceCplexRowForm` |

### Status mapping

The status table above (CPLEX column) is `CplexLpBackend::statusFromCplex`;
`LpIfaceCplexStatusMap` pins it, including MIP and feasopt codes as
`kError`. Since stage 5b `solve` narrows the objective-limit codes: without
a requested cutoff (the backend then sets `OBJULIM` / `OBJLLIM` to CPLEX's
"no limit" ±1e75 for the solve) or when barrier stopped, they are
`kUnknown`, because barrier also ends with `CPX_STAT_ABORT_DUAL_OBJ_LIM` when
its objective leaves `CPX_PARAM_BAROBJRNG` (1e20), a divergence sign on an
infeasible LP, not a cutoff (`LpIfaceConformanceBarrierNoSpuriousCutoff`).
`CPX_STAT_ABORT_USER` is always `kInterrupted` (only the request's
flag terminates), `CPX_STAT_ABORT_DETTIME_LIM` always `kWorkLimit` (only the
request's work limit sets `DETTILIM`).

### Capabilities

| Capability | CPLEX | Note |
|---|---|---|
| `kLpCapabilityFarkasRay` | yes | `CPXdualfarkas`; none after a presolve proof or a primal-simplex verdict (`has_ray = false`, `kOk`) |
| `kLpCapabilityTableau` | yes | Native: the HiGHS shadow (`LpHighsShadow`) is not needed for CPLEX |
| `kLpCapabilityDualEdgeWeights` | yes | `CPXgetdnorms`: CPLEX's dual pricing norms in its own (scaled) space, not `\|\|e_p^T B^{-1}\|\|^2` of the unscaled LP. HiGHS's DSE weights are scaled-space too; both are scoring aids |
| `kLpCapabilityBasisEdgeWeights` | yes | Payload (conventions table); a warm re-solve after `setBasis` with it takes 0 iterations |
| `kLpCapabilityIterateSnapshot` | no | CPLEX cannot store a factorization; the base emulation keeps an `LpBasis` (with the norms) |
| `kLpCapabilityPrimalSimplex`, `Barrier`, `Crossover` | yes | |
| `kLpCapabilityFirstOrder` | no | CPLEX 22.1 has no first-order LP method; refused before any work |
| `kLpCapabilityPrimalStart` | yes | `CPXcopystart` with column values only; drops the basis (`basisValid` false until the solve). CPLEX uses the start in primal simplex and crossover only: dual simplex and `CPXlpopt`'s automatic choice ignore it (25fv47 from its optimum: 1889 iterations by dual simplex, 68 by primal, review probe). So a `kDefault` solve with a pending start runs `CPXprimopt` while `CPX_PARAM_LPMETHOD` is automatic; an explicit `kDualSimplex` keeps its method and ignores the start. The header says a backend may use the start only in some methods |

### Effort, limits and the interrupt

- **Effort.** `nativeEffort()` is the sum of `CPXgetdettime` deltas around
  this instance's optimizer calls (both calls of an `INForUNBD` re-solve).
  `nativeEffortPerUnit()` is `CplexLpBackend::dettimePerWorkUnit()`, 1.0
  provisionally in stage 5a, **3.2e-6 since stage 5b**
  ([calibration](#calibration-of-the-work-unit)). Measured (open question 4): one HEkk tick is about
  1.25e-6 CPLEX deterministic ticks, so **every budget expressed in LP work
  units is about 10^6 times too loose on CPLEX until stage 5b calibrates
  the constant**. No caller can reach CPLEX before then.
- **Work limit.** `DETTILIM` covers dual and primal simplex, barrier and
  crossover: a limit between barrier-only and barrier-plus-crossover work
  stops inside crossover (status 25, no basic solution). With presolve
  off it is tight on simplex (25fv47: limits 1, 10, 80 stop at 1.29,
  10.34, 80.62). With presolve on, CPLEX checks `DETTILIM` only after a
  start-up phase that cannot be interrupted: greenbea and 80bau3b stop at
  about 96 work for limits of 0, 1 and 3 (presolve alone measures 9.6 and
  8.6), 25fv47 at the limit (review probe). `honoursWorkLimit` and
  `countsAllWork` are true for every method the backend offers,
  `honoursInterrupt` too; for CPLEX "counts all work" means the limit
  bounds the whole solve up to that non-interruptible start-up phase.
  **Stage 5b calibration item:** measure the start-up overshoot (in units,
  after calibration) per family and decide whether presolve-on solves
  under a tight work limit need a correction.
- **Interrupt** (open question 2). `CPXsetterminate` registers the
  instance's `volatile int terminate_` once. A solve with a flag copies a
  preset flag into it before the call (CPLEX stops before its first
  iteration, status 13 with 0 iterations, for simplex and barrier alike) and
  installs a legacy LP callback (`CPXsetlpcallbackfunc`, per environment,
  removed after the solve) that polls the atomic once per iteration of every
  algorithm and stops the solve when it is up. No watcher thread, nothing
  installed for solves without a flag. Measured latency from raising the
  flag on another thread to the solve returning, dual simplex without
  presolve, 5 runs each: greenbea mean 0.72 ms (max 0.90), 80bau3b mean 0.57
  ms (max 0.71); barrier one run each: 3.8 ms and 1.0 ms. HiGHS on the same
  runs: 0.51 / 0.66 ms simplex, 1.0 / 0.5 ms barrier. The LP callback is
  CPLEX's legacy callback API, still in 22.1.2; should it go, a watcher
  thread mirroring the flag into `terminate_` is the fallback.

### Environments (open question 3)

One environment per instance, so instances share no mutable state and each
worker owns its own; parameters never leak (`LpIfaceCplexEnvironments`).
Measured on the Mac: the process's first `CplexLpBackend` 0.73 ms (CPLEX
initialisation), each further one 0.032 ms with 200 open at once, destroying
0.013 ms; `clone()` of a solved adlittle 0.069 ms (HiGHS: 0.124 ms). The
licence accepted 200 simultaneous environments (no token per environment
seen). A `CPXcloneprob` across environments also works, but the clone uses
the documented model and basis calls instead.

### Other open questions

- **Open question 8** (backend defaults on the repair LP and EF). CPLEX's
  default `EPOPT` and `EPRHS` are both 1e-6 (HiGHS 1e-7) and are what those
  two sites would get on CPLEX; stage 5b's matched runs decide whether to
  pin them. A tolerance below CPLEX's 1e-9 floor is clamped with
  `kWarning` (the relaxation's settings are within range).

### Tests

The bitwise cases stay HiGHS-only. The conformance cases loop over every
compiled backend (`conformanceBackends()`); `LpIfaceConformanceViews` and
`LpIfaceConformancePrimalStart` (earlier stages) already did:

| Case | Asserts on every backend |
|---|---|
| `LpIfaceConformanceSolve` | 2x1, avgas, adlittle, 25fv47, the row-kinds LP, a ranged LP (both senses), infeasible, unbounded; presolve default/off/on: status; objective within 1e-7 of raw HiGHS; primal and dual feasibility, `c - A^T y = d`, activities, objective with offset, dual signs and complementarity against the basis statuses; live state equals the snapshot |
| `LpIfaceConformanceDualSigns` | the ranged LP's unique primal and dual solution equals HiGHS's to 1e-9 in both senses; the ranged rows' statuses |
| `LpIfaceConformanceBasisRoundTrip` | get -> set -> get; 0-iteration warm re-solve on the same instance, a fresh one, and every other backend (statuses equal up to `kLower`/`kUpper` on equality rows and fixed columns); `clearSolverState` drops the basis |
| `LpIfaceConformanceEdits` | column bound, cost, row bound (kind changes ranged -> one-sided -> equality -> free -> ranged), infinite inputs, coefficient, sense and offset edits: the held model is exactly the edited one, and the warm re-solve matches a from-scratch solve |
| `LpIfaceConformanceAddDelete` | `addRows` (all row kinds, an empty row), `addCols` (with and without entries), `deleteRowsRange` / `Mask`, `deleteColsRange` / `Mask` (mask output): held model and warm re-solve against scratch |
| `LpIfaceConformanceFarkas` | warm dual simplex after an edit to infeasibility: a ray, and the proof inequality holds; cold with presolve: no ray or a valid one |
| `LpIfaceConformanceTableau` | header (basic, distinct, basic `'G'`/free/`'R'` logicals on the ranged LP), `B^{-1}B = I` against `[A I]`, tableau rows = `B^{-1}_p A`, tableau columns (unit at basic structurals, consistent with the rows), dense = sparse, positive edge weights, range refusals |
| `LpIfaceConformanceLimits` | relative and absolute work limits (`kWorkLimit`, work >= limit, < full), barrier under a work limit where it counts all work, preset interrupt (with an exhausted work limit too), interrupt raised mid-solve on greenbea, iteration and time limits (also negative), cutoff, the maximisation-cutoff refusal, call outcomes, restoration |
| `LpIfaceConformanceMethods` | primal simplex, barrier with default/on/off crossover reach the optimum; crossover on gives a basis; a missing method is refused before any work |
| `LpIfaceConformanceClone` | configured tolerance, model, views, basis copied; effort 0; 0-iteration warm solve; independence; destruction order |
| `LpIfaceConformanceThreads` | `kSerial` and `kFixed(1)` solves on a fresh thread |
| `LpIfaceConformanceCrossedBounds` | crossed row and column bounds (edits in a batch, loads, added rows) are accepted and reported as given; the next solve is `kInfeasible` with 0 iterations, 0 work and no ray, while any stays crossed; uncrossing matches a from-scratch solve; a 1e-10 crossing solves |
| `LpIfaceConformanceCrossedBoundsHint` | a `kLpHintNodeResolve` solve with a crossed column or row is `kInfeasible` (0 iterations, 0 work, no ray) on both backends and on the HiGHS `optimizeLp` entry; crossings carried by an added row and removed by deletions |
| `LpIfaceConformanceInvalidBounds` | `[+inf, ...]` / `[..., -inf]` refused by loads (previous model kept), bound edits and adds |
| `LpIfaceConformanceIndexRange` | out-of-range indices on every indexed call and duplicate entries in added rows/columns refused, nothing changed |
| `LpIfaceConformanceEmptyModel` | column-less LPs (optimal / infeasible from the row bounds), the empty model |

CPLEX-only (`LP_IFACE_HAVE_CPLEX`): `LpIfaceCplexStatusMap`,
`LpIfaceCplexRowForm` (row forms, mirror against CPLEX's own arrays,
the crossed-row placeholder per row of a batch), `LpIfaceCplexBasisConventions` (raw `CPXgetbase`
against the neutral statuses, a nonbasic free row),
`LpIfaceCplexEnvironments`, `LpIfaceCplexCrossedRefresh`,
`LpIfaceCplexPresolveUnboundedOrInfeasible`
(also the re-solve's remaining iterations) and `LpIfaceCplexPrimalStartMethod`
(a start pays under `kDefault`).
`LpIfaceSelection` checks availability per build.

### Validation

| Build | Result |
|---|---|
| Default (`LP_IFACE_CPLEX=OFF`, `ALL_TESTS=ON`) | full `ctest` 280/280, `ctest -R hbs --no-tests=error` 112/112, every `[lp_iface]` case on its own (54 after the re-review fixes) |
| `LP_IFACE_CPLEX=ON`, `CPLEX_ROOT` the Studio root | full `ctest` 280/280, `ctest -R hbs` 112/112 (the solver still uses HiGHS), every `[lp_iface]` case on its own (61, the conformance cases running on both backends) |
| Review follow-ups, `-j 1`, OFF build against the stage 4 head 54564fd52d | interdiction40-7, 2AP05-1, enigma-0.500000: identical except wall-clock fields (the offset change for column-less LPs is unreachable from the solver) |
| Re-review fixes, `-j 1`, OFF build against 54564fd52d | the same three: identical except wall-clock fields, heuristic rows included; median wall over 7 alternating runs 1.000x (2AP05-1) and 0.995x (enigma-0.5) with the crossed tracker and the add-vector check |
| Solver, OFF vs ON binary, `-j 1` | interdiction40-7 and general20-20-10-20-20-4: identical reports except the heuristics table's wall-time column |
| Configure | `CPLEX_ROOT` as the Studio root and as its `cplex/` directory both resolve; a missing root or a wrong one stops the configure with a message |

Neutrality: `grep -niE 'highs|ekk|synthetic|cplex|cpx'
highs/lp_iface/LpSolverTypes.* highs/lp_iface/LpSolverInterface.*` prints
the stage 2 exceptions plus the enumerator `LpBackendKind::kCplex`
(`LpSolverTypes.h`, `LpSolverTypes.cpp`) and its name string `"cplex"`
(`LpSolverTypes.cpp`).

### Narrow crossings and the tolerance (re-review)

- **What the views show.** A crossing below the primal feasibility
  tolerance is solved, not answered: HiGHS snaps the bounds in its model
  (`infeasibleBoundsOk`: to the lower end if it is an integer, else the
  upper end if it is, else the midpoint), so its views show the snapped
  bounds after the solve. Round 3 found that CPLEX re-judged the crossing
  at every solve instead: it solved a midpoint placeholder, its views kept
  the bounds as given, a later tighter tolerance could turn the verdict
  into `kInfeasible` where HiGHS (snapped for good) stays optimal, and the
  crossing kept the count above 0, so every solve paid an O(n + m) scan.
  The contract allows "the views may show what the backend solved", so the
  CPLEX backend now does what HiGHS does: its placeholder is HiGHS's snap
  value, and a solve with only narrow crossings snaps them in the mirror
  too (the count returns to 0). Both backends now show `[4, 4]` after
  solving a row given as `[4 + 1e-10, 4]`, and keep it under a later
  1e-9 tolerance (`LpIfaceConformanceCrossedBounds`).
- **Which tolerance.** The verdict compares the crossing with the
  backend's primal feasibility tolerance, and the defaults differ: HiGHS
  1e-7, CPLEX `EPRHS` 1e-6. A crossing of 5e-7 is therefore `kInfeasible`
  on HiGHS and solved on CPLEX unless `LpSettings::primal_feasibility_tolerance`
  is configured. The MIP always configures it (`relaxationSettings`: the
  MIP feasibility tolerance), so the node LP, the probe and the repair LP
  get the same verdict on both backends; an auxiliary LP left at the
  backend default does not (stage 5b's matched runs, open question 8).

### Invalid bounds (re-review)

A lower bound of `+inf` or an upper bound of `-inf` (`[+inf, +inf]`,
`[+inf, -inf]`, `[+inf, 5]`, `[5, -inf]`; `|v| >= 1e20` counts as
infinite) has no feasible point, and the backends disagreed: CPLEX
accepted every such load and edit (solving `[+inf, +inf]` on a column to
`kOptimal`), HiGHS refused every edit and add but kept the model of a
refused `passModel`. Contract (`lpBoundsValid` in `LpSolverTypes.h`, the
edit section of `LpSolverInterface.h`): such a bound is invalid, and a
load, bound edit or add refuses it with `kError` and the model unchanged,
on every backend. The HiGHS backend checks loads (`loadModel`,
`loadHighsLp`; O(n + m), loads only) and relies on HiGHS for edits; the
CPLEX backend checks loads, bound edits and adds.
`LpIfaceConformanceInvalidBounds` covers the four pairs on loads (the
previous model kept), set and range bound edits and adds, on both
backends.

### Index validation (re-review)

CPLEX checks no index unless its data check is on: `addRows` / `addCols`
accepted out-of-range indices (column 99 of a 2-column LP was stored as
column 0) and duplicate entries in one row or column (the solve then
failed). HiGHS refuses all of them, but a refused `addCols` could leave its
cost appended to `col_cost_` (so `getModel` returned a 5-cost model with 4
columns). Both backends now check the add vectors first through the
base class's `validAddVectors` (starts tiling `[0, num_nz]`, indices in
range, no index twice in one vector; O(num + num_nz) amortised, marks kept
between calls) and refuse with `kError` before touching their solver. Every
other indexed entry point (the `change*` set and range forms,
`changeCoefficient`, `delete*Range`, `getColumn`, `getRow`, the tableau
positions and columns) already refused out-of-range indices on both
backends; `LpIfaceConformanceIndexRange` checks all of them, and that
nothing changed (counts after each call, the held model, the warm optimum).

Round 3 added the values: HiGHS also appends an `addCols`' cost and
bounds (an `addRows`' row bounds) before it refuses a coefficient with
`|a| >=` its `large_matrix_value`, leaving `num_col_` and `col_cost_` out
of step, while CPLEX accepted such a coefficient. `validAddVectors` now
also refuses a value that is not finite or has `|a| >= kLpLargeMatrixValue`
(`LpSolverTypes.h`, 1e15: HiGHS's default `large_matrix_value`), so both
backends refuse with nothing changed. A HiGHS run with a raised
`large_matrix_value` still gets the neutral 1e15 limit on adds. Only
error paths change: the MIP's cut rows never reach 1e15 (HiGHS refused
them before), and the `-j 1` control is identical.

Also round 3: a set-form edit (`changeColCosts`, `changeColBounds`,
`changeRowBounds`) listing an index twice breaks the header's "no
duplicates". HiGHS refuses it with nothing changed; CPLEX let the last
value win. The CPLEX backend now checks the set with the base class's
`validIndexSet` (range and duplicates, O(k), no allocation once its marks
have grown) and refuses it the same way. The HiGHS backend keeps relying
on HiGHS's own check, so its hot path (the node LP's bound flushes) is
unchanged; any duplicate from the MIP would already have been an error
there, and the `-j 1` control is identical. `LpIfaceConformanceIndexRange`
covers the three edits on both backends.

### Limitations and findings against the contract

None needed a contract change. To decide in stage 5b or later:

1. **Crossed bounds** (decided in the stage 5a review). Contract: every
   load and edit accepts `lower > upper` and the views report it; while a
   row or column crosses by at least the primal feasibility tolerance the
   next solve returns `kInfeasible` with no ray, no iterations and 0 work,
   and may drop the basis; a narrower crossing may be solved with
   consistent bounds, for every request, hints included. HiGHS does this
   in `calledOptimizeModel` (`infeasibleBoundsOk`; its load returns
   `kWarning`, which the header allows), but its node-resolve fast lane
   `optimizeLpNodeResolve` skips the check: with a column crossed by 1.0 a
   `kLpHintNodeResolve` solve returned `kOptimal` after 4 iterations
   (re-review probe). The MIP never reaches that (domains snap crossings
   below the feasibility tolerance, wider ones mark the domain infeasible,
   and every `resolveLp` caller checks `infeasible()` first), but the
   interface did not enforce it. The HiGHS backend now keeps a crossed
   tracker: `num_crossed_` counts entries with `lower > upper`; bound
   edits update it for the entries they touch (O(k)), loads, clones,
   external changes, deletions while it is nonzero and solves while it is
   nonzero recount (HiGHS snaps narrow crossings in place), and added
   rows/columns are checked on their own. A hinted solve takes the fast
   lane only while it is 0, else the full `optimizeLp`, so nothing changes
   when nothing crosses: `-j 1` against the stage 4 head 54564fd52d is
   identical on interdiction40-7, 2AP05-1 and enigma-0.500000 (wall-clock
   lines aside), and the median wall over 7 alternating runs is 1.005x on
   2AP05-1 (19,446 nodes) and 0.993x on enigma-0.5 (35,866 nodes), noise.
   `LpIfaceConformanceCrossedBoundsHint` checks a hinted solve with a
   crossed column and a crossed row on both backends and on the HiGHS
   `optimizeLp` entry (it fails without the tracker: the fast lane
   iterates). A row with `lower > upper` has no CPLEX form (a negative
   `rngval` means `[rhs + rngval, rhs]`, a different nonempty row), so the
   CPLEX backend writes an `'E'` row at a snap value per crossed row (a
   batch no longer fails as a whole, which left the node LP's
   `flushDomain` with stale rows), crossed columns likewise at the snap
   value (both HiGHS's rule since round 3), keeps the true bounds in the mirror and answers the solve
   itself (`CPX_PARAM_EPRHS` as the tolerance); uncrossing writes the real
   row back. A crossed tracker (`num_crossed_`, maintained like HiGHS's:
   O(k) per bound edit, recounts on loads, refreshes and deletions while
   nonzero) makes the solve's crossed check O(1) while nothing crosses. A
   mirror refresh (`notifyExternalChange`, or the backend's own recovery
   after a failed CPLEX call) keeps the true bounds of every crossed entry
   whose placeholder CPLEX still holds; before the re-review it re-read
   the placeholders, so a failed call elsewhere turned crossed entries into
   midpoints and the next solve could be optimal for an infeasible LP.
   `LpIfaceCplexCrossedRefresh` forces a CPLEX-side failure with a crossed
   row and column present: with `DATACHECK` on, an `addCols` whose cost is
   NaN passes the backend's own checks (bounds and matrix values are
   checked, costs are not) and CPLEX refuses it, which takes the refresh
   path; then a refresh after `notifyExternalChange`. With the
   preservation disabled the case fails right after the failed add. (A NaN
   bound, used before, is now refused by `lpBoundsValid` before CPLEX.)
2. **Equality rows' status** (decided in the review). The header said
   equality rows use `kLower`, but HiGHS reports `kUpper` for the
   row-kinds LP's equality row, and CPLEX reads `kLower`. Contract now
   (`LpBasisStatus`): on an equality row or a fixed column a nonbasic
   `kLower` and `kUpper` are equivalent, a backend may report either and
   `setBasis` accepts either. `LpIfaceConformanceBasisRoundTrip` installs
   the swapped statuses into every backend (0-iteration re-solve).
3. **A column-less LP's objective** (decided in the review). HiGHS
   reported 0 for its `kModelEmpty`, CPLEX the offset. Contract
   (`LpStatus::kOptimal`): the objective is the offset. The HiGHS backend
   now reports the offset in `fillResult` and `objectiveValue()` for
   `kModelEmpty` only. Bitwise neutral for the solver:
   `HighsLpRelaxation::run` sends a column-less LP to its error branch
   before reading an objective, the stage 4b audit found no column-less
   aux LP, and the `-j 1` control (interdiction40-7, 2AP05-1,
   enigma-0.500000) is identical to the stage 4 head (54564fd52d).
4. **Work units.** The provisional `nativeEffortPerUnit` of 1.0 was about six
   orders of magnitude off (above); stage 5b calibrated it (3.2e-6) before
   any site could run on CPLEX.
5. **HiGHS-only set-up.** The relaxation's HiGHS tuning, solve entry and
   profiling, the frozen-randvec guard and the root race (M8) go through
   `HighsLpBackend::from()` and are skipped on CPLEX by construction; M8
   refuses itself. A coarse neutral scaling toggle (stage 4b decision 5)
   would map to `CPX_PARAM_SCAIND`.
6. **Factorization after edits** (decided in the review). Contract
   (`hasFactorization`): it may be false after `setBasis` or after any edit
   until the next solve; when true it describes the current basis and
   matrix. Measured on the ranged fixture: CPLEX keeps it across column
   bound, cost, objective sense/offset and nonbasic-coefficient edits and
   drops it on row-bound edits that change the row's sense (before the
   [CPLEX tuning](#cplex-tuning) on every row-bound edit), a
   basic coefficient, `setBasis` and structural edits; HiGHS keeps it
   across bound (row and column) and cost edits and drops it on any
   coefficient change, `setBasis` and structural edits.
   `LpIfaceConformanceTableau` checks `B^{-1}B = I` against the current
   matrix after each edit whenever a factorization survives. Every current
   tableau caller solves first; the DVS walk (B12) sets its pivoted basis
   and re-solves before reading.

## Stage 5b: selecting the backend

Stage 5b makes the CPLEX backend selectable, calibrates its work unit and
validates every interface site on it end to end. With the default (`highs`)
nothing changes: the `-j 1` control is identical to the stage 5a head.

### Selection

| Piece | Form | Why |
|---|---|---|
| HiGHS option `lp_backend` | `highs` (default) \| `cplex`; `HighsOptions::lp_backend`, a non-advanced (user-facing) string option, like `solver` | Every MIP-layer site already holds the `HighsOptions` of the MIP it serves (`options_mip_`), and sub-MIPs copy them, so a HiGHS option reaches the node LP, its copies and every MIP auxiliary LP with no new plumbing, and it is per solver instance: two `Highs` objects in one process can differ, threads cannot race on it, and a test can flip it locally. No process-wide global |
| Validation | `optionLpBackendOk` in `checkOptionValue`: a name `lpBackendFromString` knows and `lpBackendAvailable` reports compiled in | `cplex` in a build without `LP_IFACE_CPLEX` is refused when it is set (`kError`, the value kept), the same path as `solver=hipo` without HiPO. Never a silent fallback |
| Reading it | `lpBackendFromOptions(const HighsOptions&)` (`HighsLpBackend.h`) | The neutral layer names no HiGHS type; the HiGHS adapter header already holds the HiGHS-side helpers. `defaultLpBackend()` stays the build default (`kHiGHS`) and is now only the fallback of an unparsable value, which the validation makes unreachable |
| Licence | `HighsMipSolver::run` (top level) creates one instance of the selected backend before building any LP; failure ends the solve with `kSolveError` and the backend's message | A compiled-in backend can still fail to open (CPLEX without a licence); the node LP's constructor cannot report that |
| Bilevel CLI | `--lp-backend <name>` -> `Options::lp_backend` -> `KktReformulation::configure` writes the option on the KKT model before the `--highs-option` list (which can override it: `--highs-option lp_backend=cplex` is the same switch) | The pattern of `--seed` / `random_seed`. A HiGHS option alone would be reachable through `--highs-option`, but a flag gets the usage-time check and the banner row |
| CLI check | `--lp-backend` is validated through a probe `Highs` at parse time (exit 1 before the instance loads: `Invalid --lp-backend 'cplex': expected highs (cplex is not compiled into this build)`); `build_reformulation` resolves the effective value once (flag, then the raw options) and opens the backend before presolve | A licence failure is an exception before any work, not a numerical failure later |
| Bilevel auxiliary LPs | `make_aux_lp(LpBackendKind, LpSettings)`; `aux_lp_backend(const Highs&)` reads the option of the KKT model an engine is built from (greedy, rounding and DVS store it at construction; Slater, strategy cuts and the dual completion read it from the KKT model they receive); the recession check gets it through `LLPresolveOptions::lp_backend` | Per instance again. The kind is a required argument of `make_aux_lp`, so no site can stay on HiGHS by omission |
| Banner | `LP backend` names the resolved backend (flag, then the raw options, as `configure()` applies them), printed when the flag is given or the result is not HiGHS; the `Root LP` row lists the selected backend's race lanes (since the [neutral race](#root-race-on-the-interface); before, `Dual simplex` on a non-HiGHS backend). Fixed after the stage 5b review: it first showed the raw flag, so `--highs-option lp_backend=cplex` alone printed no row and a racing `Root LP` line | A default banner is unchanged |

### Site coverage

Every row was checked in `--lp-backend cplex` runs with an instrumented copy
of the solver that tags each `LpSolverInterface::solve` with its caller and
backend (scratch only, not committed): the only HiGHS-backend interface
solves left in a CPLEX run are PADM's (below).

| Site | Backend with `cplex` | How it was checked |
|---|---|---|
| M1 node LP, M2 dive, M5 complementarity LNS, M6 root probing, sub-MIP node LPs | CPLEX (`HighsLpRelaxation` constructor; copies through `clone()`; sub-MIPs copy the options) | instrument; `Synthetic ticks` in the report now counts CPLEX work |
| M7 barrier recovery | CPLEX (`createLpSolver(lpsolver->kind())`) | not reached on the control set (no node-LP iteration limit hit). The stage 5b review forced it in a scratch copy (node-LP iteration limit 5): 56 recoveries on eil33-2_0_100 and 469 on general20-20-10-20-20-4 on CPLEX, both optima correct; it exposed the spurious `kObjectiveCutoff` fixed in fe0b4e8fae |
| M10 repair LP | CPLEX | instrument (`transformNewIntegerFeasibleSolution`); `[repair]` lines |
| M11 λ-cleanup LP | CPLEX | instrument; `[lambda-cleanup] ... fallbacks=0 (... error=0)` |
| M12 SD probe, M13 EF | CPLEX | instrument; `[sd-root-agg]` lines, `SD root block` row |
| B2 Kelley, B3-B6 Slater, B7-B9 greedy, B10 polish, B11-B13 DVS, recession check | CPLEX | instrument; their `-V` lines; no `[aux-lp]` failure line |
| B14 dual completion | CPLEX (`aux_lp_backend` of the KKT model) | not reached by the control set (it serves user heuristics). The stage 5b review drove it with a user-heuristic driver (`primal` submissions): completed, certified and injected on tree-50, tree-80 and rndgraph-50, as on HiGHS |
| B1 KKT MIP (the branch and bound) | HiGHS: it is the MIP solver; only its LPs move | -- |
| B15/B16 PADM | HiGHS. PADM builds its own `Highs` blocks (`hgs_init`, no `passOptions`), so they never see `lp_backend`; in `mip-lp` and wherever a block is a MIP, that MIP's node LPs stay on HiGHS too | instrument: tree-50's 17 HiGHS-backend node-LP solves all come from `PadmReformulation::solve_1st` |
| M8 root LP race | CPLEX lanes (barrier with crossover, primal simplex) since the [neutral race](#root-race-on-the-interface); before, `rootRaceEligible` refused a non-HiGHS backend | `-j 2` / `-j 4` runs, `-V` race lines |
| M9 analytic centre | HiGHS: its own `Highs` IPM with `run_centring`, not an interface site; it reads the MIP's model, not the LP backend | code path |
| A plain LP through `Highs::run` | HiGHS (not an interface site) | -- |

### Calibration of the work unit

Open question 4. Method: an instrumented scratch copy of the solver (never
committed) dumped the model and start basis of sampled
`LpSolverInterface::solve` calls of 16 HiGHS-backend bilevel runs (the stage 4
control and site-firing instances, `-j 1`; every site class except M7 and the
dual completion, which did not fire), 2,447 LPs in all. A replay program
loaded each into a fresh HiGHS and a fresh CPLEX instance with the site's
tolerances, presolve and method, installed the same start basis (no
payload, so both recompute their pricing weights), solved without limits and
recorded HEkk ticks against CPLEX deterministic ticks. Both backends agreed
on status and objective (1e-6 relative) on all 2,447. 1,091 replays took 0
HEkk ticks (warm 0-iteration solves, see start-up below), leaving 1,356 for
the ratio:

| Site | Method | LPs | CPLEX ticks per HEkk tick: geomean | p10 | p50 | p90 | Σ CPLEX / Σ HEkk |
|---|---|---|---|---|---|---|---|
| node LP (M1-M6) | dual | 343 | 1.2e-5 | 2.1e-6 | 8.4e-6 | 1.2e-4 | 2.4e-6 |
| λ-cleanup | default | 563 | 9.5e-6 | 1.1e-6 | 7.6e-6 | 1.3e-4 | 1.2e-6 |
| DVS | default | 332 | 1.6e-4 | 4.8e-6 | 8.9e-5 | 1.6e-2 | 6.5e-6 |
| repair | dual | 16 | 9.4e-6 | 4.0e-6 | 1.1e-5 | 3.3e-5 | 2.2e-6 |
| SD probe / EF | default | 16 | 5.6e-6 | 2.0e-6 | 3.7e-6 | 2.5e-5 | 3.8e-6 |
| Slater HPR / CC | primal | 51 | 8.5e-6 | 5.8e-6 | 8.2e-6 | 1.1e-5 | 7.9e-6 |
| greedy, polish, strategy cuts, Slater screen | default | 35 | 1.2e-6 .. 3.7e-5 | | | | 1e-6 .. 1.9e-5 |
| **all** | | 1,356 | 2.0e-5 | 1.3e-6 | 1.2e-5 | 6.7e-4 | 1.9e-6 |

The ratio is not a constant: it falls with the size of the solve, because
CPLEX counts a per-solve start-up that HEkk ticks do not.

| HEkk ticks of the solve | LPs | geomean ratio | p10 | p90 |
|---|---|---|---|---|
| ≤ 1e3 | 244 | 1.0e-3 | 8.0e-5 | 1.8e-2 |
| 1e3 .. 1e4 | 299 | 4.4e-5 | 1.2e-5 | 2.6e-4 |
| 1e4 .. 1e5 | 282 | 7.9e-6 | 1.9e-6 | 3.1e-5 |
| 1e5 .. 1e6 | 240 | 3.9e-6 | 9.0e-7 | 2.1e-5 |
| 1e6 .. 1e7 | 217 | 4.0e-6 | 6.6e-7 | 1.2e-5 |
| > 1e7 | 74 | 1.2e-6 | 2.3e-7 | 3.8e-6 |

Fits over the 1,356: affine `dettime = 0.158 + 3.16e-6 · ticks` (log-space
least squares, rms log error 1.31); proportional over the solves above 1e5
ticks `3.35e-6` (rms 1.20, p10..p90 7.4e-7..1.5e-5); a proportional fit over
all of them is pulled to 2e-5 by the start-up (rms 2.51). On this machine
CPLEX ran 2.06e3 deterministic ticks per second and HiGHS 5.9e8 HEkk ticks
per second over the same replays, an equal-wall-time ratio of 3.5e-6.
Matched runs (the same 16 instances on each backend, every solve tagged)
agree in the large: node-LP work per LP iteration in units is 0.61x
HiGHS's, DVS 1.0x, Slater 0.58x, repair 0.65x, while the small-LP sites sit
at the ends (λ-cleanup 0.24x, greedy 16x: its few, small, presolved solves
are start-up dominated).

**Chosen: one constant, 3.2e-6** (`CplexLpBackend::dettimePerWorkUnit()`):
the affine slope, the large-solve fit and the wall equivalent agree within
10 %, and budgets that matter (the λ-cleanup floor 2e6 units, DVS and greedy
budgets in seconds × `det_ticks_per_sec` = 2.1e8) live in the range those
fits describe. Not per method: HEkk ticks count no barrier work (a HiGHS
barrier solve without crossover is 0 units), so there is nothing to fit a
barrier constant against, and no interface site with a work limit runs
barrier except the DVS dual start, where CPLEX's limit now bounds the whole
solve instead of only the clean-up (stricter, never looser). No barrier solve
fired in the dumped runs. The HiGHS factor stays exactly 1.0. The spread
means a budget denominated in units is honoured on CPLEX only within about
an order of magnitude per solve, and somewhat less over a site's many solves.

### CPLEX start-up and small budgets

CPLEX counts work before its first iteration that HEkk ticks do not
(presolve, the initial factorization and pricing norms after `setBasis`), and
it checks `CPX_PARAM_DETTILIM` only after that phase. Measured on the
replayed LPs (1,083: all auxiliary ones plus 12 node and 12 λ-cleanup LPs per
run), cold, CPLEX only, at limits of 0, 1e-3, 1e-2 and 1e-1 deterministic
ticks; in units at 3.2e-6:

| Start-up before the limit is checked | nnz < 1e3 | 1e3 .. 1e4 | 1e4 .. 1e5 | 1e5 .. 1e6 |
|---|---|---|---|---|
| presolve on, p50 / max | 4.2e3 / 9.6e3 | 3.7e4 / 8.0e4 | 3.5e5 / 1.1e6 | 2.3e6 / 3.5e6 |
| presolve off, p50 / max | 1.6e4 / 6.0e4 | 1.5e5 / 4.2e5 | 4.7e5 / 2.2e6 | 1.2e6 / 1.0e7 |
| warm 0-iteration re-solve after `setBasis`, by site (p50 / max) | λ-cleanup 8.7e4 / 3.0e5; DVS 1.0e4 / 5.1e5; node LP 1.7e5 / 2.0e6; repair 2.7e4 / 8.8e4 | | | |

So the overshoot grows with the model, about 3-20 units per nonzero, and
presolve off is not cheaper cold (the crash and first factorization of the
full model replace presolve). In practice:

- **λ-cleanup** (root-primal floor `max(2e6, 0.02 · root-LP ticks)`): its
  LPs have p50 1.9e3 nonzeros; a warm re-solve's start-up is 4-15 % of the
  2e6 floor. A cold rebuild on a large closure system (5e4 nonzeros) can
  spend a few hundred thousand units before the first check. In the matched
  runs no CPLEX λ-cleanup solve stopped at its limit (HiGHS: 113 of 49,312),
  because CPLEX's λ-cleanup LPs cost 0.24x HiGHS's units per iteration.
- **DVS**: a call's budget is seconds × 2.1e8 (2e7 units for 0.1 s), well
  above its LPs' start-up (p50 1e4 units) while it is fresh; no DVS solve
  stopped at a limit in the matched runs.
- **Remaining-budget limits drain to a 1-unit floor.** Several sites pass
  what is left of a budget as the next solve's limit, floored at 1 unit:
  the DVS walk (`dual_vertex_search.cpp`, `max(1, left · tps / kTick)`),
  greedy (`bilevel_greedy.cpp`, `max(1, tick_budget_ - ticks_run_)`), the
  root-primal dive and CLNS (`HighsRootPrimal.cpp`,
  `max(1, (time_budget - effort) · tps / k_tick)`), the dual completion B14
  (`kkt_heuristics.cpp`, `max(1, budget · det_ticks_per_sec)`) and the cold
  repair re-solve's remainder (`HighsMipSolverData.cpp`,
  `repair_tick_cap - result.work`). User determinism caps are small too
  (`TestUserHeuristics`' flood cap 0.002 effort-s ≈ 4.2e5 units). As such a
  budget drains, its last limits do sit below the start-up of the LP they
  bound, and on CPLEX each such solve can overshoot by one start-up: up to
  1e6-1e7 units on the KKT-sized LPs (table above), where HiGHS stops after
  its first iteration (2.4e4-2.5e5 units). The node LP's work deadline did
  exactly that in the matched runs (three CPLEX solves, 0.8-1.5e6 units
  past it).

No correction was added. The overshoot is deterministic (CPLEX's start-up
is counted in deterministic ticks, so a run reproduces) and bounded per
solve by one start-up of that LP, so a draining budget overspends by at
most one start-up per solve it still admits, and sites that loop on a
remaining budget stop once it is spent. Budgets therefore keep their
order of magnitude on CPLEX, not their exact value at the tail; the
start-up is real work that HiGHS's ticks do not see.

### Tolerances on CPLEX (open question 8)

`configure` writes a tolerance to `CPX_PARAM_EPRHS` (primal) and
`CPX_PARAM_EPOPT` (dual) only when the site sets one (the seed likewise: the node LP passes the MIP's `random_seed`, the other sites keep CPLEX's); otherwise CPLEX keeps
its defaults, 1e-6 for both (HiGHS: 1e-7 for both). Read back from CPLEX
inside `--lp-backend cplex` runs by the instrumented copy, per site:

| Site | Settings source | CPLEX EPRHS / EPOPT seen | Verdict |
|---|---|---|---|
| Node LP (M1-M6) and clones | `relaxationSettings`: MIP feasibility tolerance and a tenth of it | 1e-6 / 1e-7 | as on HiGHS |
| SD root probe (M12) | `relaxationSettings` | 1e-6 / 1e-7 | as on HiGHS |
| Slater HPR, CC, certificate (B3, B4, B6) | pinned 1e-7 / 1e-7 | 1e-7 / 1e-7 | as on HiGHS |
| Repair LP (M10) | primal pinned: the MIP feasibility tolerance, `min(·, 1e-7)` with row pairs; dual default | 1e-6 or 1e-7 / 1e-6 | default dual acceptable: the point is re-certified |
| EF (M13) | defaults | 1e-6 / 1e-6 | acceptable: any multipliers give a valid row |
| λ-cleanup (M11) | defaults | 1e-6 / 1e-6 | acceptable (below) |
| M7 barrier recovery | defaults | not reached | acceptable: its basis is re-solved by the node LP |
| B2, B5, B7-B14, recession check | defaults | 1e-6 / 1e-6 | acceptable: stage 4b verdicts "defaults" |

The node LP's tolerances reach CPLEX through `relaxationSettings` (the
MIP feasibility tolerance and a tenth of it, plus the MIP's random seed),
and clones copy them (`CPXgetchgparam`); the Slater LPs' pinned 1e-7 reaches
CPLEX unchanged (within CPLEX's [1e-9, 1e-1] range, no clamp warning). The
rows left at CPLEX's defaults are the ones the stage 4a/4b audits already
classed as strength, not soundness, and the CPLEX defaults are *looser*
than HiGHS's on both sides, which moves each of them in the safe direction:

- **λ-cleanup** (primal and dual at default): its LP is already
  feastol-widened row by row, and a prune needs a cold `kInfeasible`. A
  looser primal tolerance can only make that verdict rarer; the dual
  tolerance only changes which dual point is picked.
- **Repair LP** (dual at default; primal pinned to `min(mip_feas, 1e-7)`):
  its point is re-certified by `solutionFeasible`.
- **EF** (both at default): any multipliers give a valid aggregate, and the
  z-cancellation check is an absolute 1e-9 of its own.
- **M7 barrier recovery** (both at default): it only produces a basis that
  the node LP then re-solves at its own tolerances.
- **Bilevel auxiliary LPs other than Slater** (both at default): every
  output is a candidate the user-solution gate certifies, a cut valid by
  construction (Kelley), or a direction checked exactly (recession).

So no site needs a pin for soundness, and none was added; whether pinning
them to HiGHS's 1e-7 would *help* on CPLEX (fewer lost repairs, different
λ picks) is a tuning question for a matched sweep, not this stage.

`presolve = kDefault` means CPLEX's default (`PREIND` on), as it means
HiGHS's `choose`; the MIP toggles the node LP's presolve explicitly
(`setPresolve`), and the instrumented runs saw the same on/off pattern on
both backends (on only in the root probe pass's fresh relaxations).

### Correctness (`-j 1`)

The stage 4 control set (bilevel instances including both `mip-lp` cases,
and plain MIPs through `highs` with `lp_backend` in an options file) and the
site-firing set, `--lp-backend highs` vs `--lp-backend cplex`, the same
`build-cplex` binary. Status and optimum agree everywhere; node and
iteration counts differ, as they must. "node limit" is HiGHS's `Solution
limit reached` under `mip_max_nodes` (exit 4 on both, as before).

| Instance | Status | Objective (highs / cplex if different) | Nodes highs / cplex | LP iterations highs / cplex | `-j 2` cplex |
|---|---|---|---|---|---|
| 2AP05-1 | Optimal | -38.85714286 | 19446 / 26458 | 107362 / 168899 | Optimal, -38.85714286 |
| 2AP05-2 | Optimal | -47.375 | 19791 / 25478 | 78479 / 125335 | Optimal, -47.375 |
| OR5x500-25_7 | Optimal | 113934.8856 | 476 / 575 | 35291 / 69124 | Optimal, 113934.8856 |
| air05-0.1 | Optimal | 25964.27629 / 25964.52658 | 403 / 377 | 26212 / 18559 | Optimal, 25964.52658 |
| bmilplib_410_10-miplp | node limit | -145 | 600 / 600 | 44770 / 10735 | node limit, -137.25 |
| bmilplib_410_10 | Optimal | -195.9685264 | 85 / 87 | 5732 / 4953 | Optimal, -195.9685264 |
| eil33-2_0_100 | Optimal | 811.7822998 | 17 / 17 | 5654 / 6742 | Optimal, 811.7822998 |
| enigma-0.5 | Optimal | 3 | 35866 / 53617 | 264578 / 373340 | Optimal, 3 |
| general20-4 | Optimal | -201.5135135 | 421 / 451 | 5715 / 5295 | Optimal, -201.5135135 |
| general30-10-2-miplp | node limit | 399856.914 / 399908.914 | 30000 / 30000 | 253661 / 241519 | node limit, 299805.914 |
| general30-10-2 | Optimal | 571.2773601 | 5740 / 6897 | 72901 / 91121 | Optimal, 571.2773601 |
| interKP-100-1-1 | Optimal | 880.601409 | 59 / 61 | 1468 / 1498 | Optimal, 880.601409 |
| interKP-400-3-1 | Optimal | 2669.596639 | 635 / 625 | 94046 / 84467 | Optimal, 2669.596639 |
| interdiction40-7 | Optimal | 148.3939394 | 1 / 1 | 79 / 79 | Optimal, 148.3939394 |
| mip-bell5 | Optimal | 8966406.492 | 316 / 226 | 1936 / 2592 | Optimal, 8966406.492 |
| mip-dcmulti | Optimal | 188182 | 5 / 5 | 6878 / 13480 | Optimal, 188182 |
| mip-enigma-0.1 | Optimal | 0 | 311 / 1 | 7103 / 259 | Optimal, 0 |
| mip-flugpl | Optimal | 1201500 | 89 / 89 | 866 / 912 | Optimal, 1201500 |
| mip-gesa2 | Optimal | 25779856.37 | 1 / 1 | 1672 / 2043 | Optimal, 25779856.37 |
| mip-infeasible-mip0 | Infeasible | inf | 7 / 5 | 382 / 226 | Infeasible, inf |
| mip-lseu | Optimal | 1120 | 66 / 7 | 7193 / 2406 | Optimal, 1120 |
| nexp-150_0_100-n1500 | node limit | 7817 | 1500 / 1500 | 16382 / 17812 | node limit, 7817 |
| plusBCPIns_10_7_1 | Optimal | 3.666666667 | 1 / 1 | 98 / 72 | Optimal, 3.666666667 |
| xuLarge500-1 | Optimal | -138.4643391 | 81 / 75 | 3927 / 4417 | Optimal, -138.4643391 |
| 2AP05-15 | Optimal | -49.6 | 15154 / 15787 | 74692 / 90115 | Optimal, -49.6 |
| T1-6-3 | Optimal | -107.5972222 | 1 / 1 | 20 / 22 | Optimal, -107.5972222 |
| air04-0.1 | Optimal | 55645.27094 | 172 / 285 | 18619 / 17715 | Optimal, 55645.76637 |
| general20-30-8 | Optimal | 446.7439695 | 2642 / 4758 | 25074 / 40842 | Optimal, 446.7439695 |
| lseu-0.9 | Optimal | 5891.1 | 28415 / 60289 | 100443 / 173150 | Optimal, 5891.1 |
| mine-90-10_50_50 | Infeasible | inf | 1 / 1 | 1322 / 1905 | Infeasible, inf |
| momentum1_0_100 | Optimal | 531439.9979 | 1 / 1 | 3103 / 5461 | Optimal, 531439.9979 |
| neos-933966_50_50-hpr | node limit | 484405 | 1 / 1 | 22289 / 8108 | node limit, 484405 |
| rndgraph-50_002 | Optimal | 9 | 394 / 319 | 70369 / 91394 | Optimal, 9 |
| satellites2-40_50_50 | Optimal | -20.99949494 / -21 | 1 / 1 | 23797 / 29115 | Optimal, -21 |
| slater-bmilplib_410_10 | Optimal | -195.9685264 | 87 / 85 | 5505 / 4387 | Optimal, -195.9685264 |
| slater-xuLarge500-1 | Optimal | -138.4643391 | 81 / 73 | 3496 / 2978 | Optimal, -138.4643391 |
| tree-25 | Optimal | 13 | 137 / 71 | 10111 / 9963 | Optimal, 13 |
| tree-50 | Optimal | 30 | 1 / 1 | 1209 / 1460 | Optimal, 30 |
| tree-80 | Optimal | 48 | 5 / 3 | 13519 / 13465 | Optimal, 48 |
| xuLarge1000-3 | Optimal | -144.8470753 | 113 / 118 | 4676 / 7067 | Optimal, -144.8470753 |

- **air05-0.1, air04-0.1 (`-j 2`), satellites2:** the objectives differ in
  the fifth or sixth digit, inside the MIP gap (0.01 %): air05 HiGHS 25964.276
  with dual bound 25961.682, CPLEX 25964.527 with dual bound 25962.334;
  each primal is above both dual bounds.
- **Node-limited runs** (the two `mip-lp` cases, nexp, neos-933966): the
  incumbents may differ and the dual bounds are consistent with both.
- **Site activity on CPLEX:** every site line of the HiGHS run appears in
  the CPLEX run with the same count or a path-dependent one: `[repair]`
  9/8, `SD root block` 28/28, `[sd-root-agg] EF` 6/8, λ-cleanup active on
  24/24 runs with `error=0` everywhere, `[dvs-*]` 19/18, `[greedy*]` 36/36,
  `[strat-cuts]` 8/8, `[slater]` 2/2, `[round*]` 17/17, recession check
  `no improving direction` 13/13. No `[aux-lp]` line, exception or `ERROR` line in
  any run, `-j 1` or `-j 2`.

**Defect found and fixed:** before 44a492b31b the follower recession check
reported `inconclusive: auxiliary model rejected` on every instance it
reached on CPLEX (6 of the 16 calibration runs). Root cause: an interface
contract gap in the HiGHS-side conversion, not CPLEX. The check builds a
row-wise `HighsLp` by hand and leaves the matrix's own `num_col_` /
`num_row_` at 0; `Highs::passModel` takes the dimensions from the LP, but
`HighsLpBackend::fromHighsLp` (the load path of every non-HiGHS backend)
transposed with the matrix's, dropped every entry and produced an
inconsistent `LpModel`, which `loadModel` refused. It now takes the
dimensions from the LP; `LpIfaceConformanceRowwiseHighsLp` loads such an LP
into every backend (it fails without the fix). The HiGHS backend loads
through `passModel` and is unaffected. Since the verdict is used only when it
finds a direction, the defect cost a presolve rule, never correctness.

### `-j 2`

The same sets with `--lp-backend cplex -j 2` (parallel tree, root probe):
status and optimum agree with `-j 1` on every instance (table above); no
`[aux-lp]` line, no λ-cleanup `refused` or `error`, no exception. Each tree
worker's relaxation is a `clone()` with its own CPLEX environment; the root
race reports `not racing: LP backend is not HiGHS`. The CPLEX thread count is
1 per instance unless asked (stage 5b commit e1bf8f33eb: CPLEX's own default
0 is its automatic count, which would have let the node LP and the M7 barrier
take every core): CPU time over wall time on 2AP05-1 is 0.99 at `-j 1` and
1.92 at `-j 2` on CPLEX (HiGHS 0.98 and 1.84), so there is no
oversubscription.

### Determinism

`--lp-backend cplex -j 1` run twice over both sets: the deterministic report
fields (`extract_det.sh`: status, bounds, nodes, LP iterations, ticks, site
lines, heuristic rows without their time column) are identical on all 41
runs, and the perf repetitions below gave one result tuple per backend and
instance. CPLEX at one thread is deterministic, and its effort is
deterministic ticks, so the work budgets keep runs reproducible as on HiGHS.

### Performance (informational)

Same binary, `-j 1`, sequential, alternating order, 3 repetitions, median
wall; the Mac was shared (load average 13-16 from other jobs), so read
ratios to about ±20 %. λ-cleanup seconds from `HBS_LAMBDA_CLEANUP_STATS`,
DVS seconds from the `[dvs-*]` lines.

| Instance | highs | cplex | ratio | λ-cleanup s highs / cplex | DVS s highs / cplex | nodes highs / cplex |
|---|---|---|---|---|---|---|
| 2AP05-1 | 1.78 | 2.98 | 1.67 | 0.51 / 0.78 | 0.06 / 0.05 | 19446 / 26458 |
| enigma-0.5 | 4.10 | 6.21 | 1.51 | 1.46 / 1.91 | 0.03 / 0.03 | 35866 / 53617 |
| general30-10-2 | 1.90 | 2.44 | 1.28 | 0.30 / 0.46 | 0.10 / 0.12 | 5740 / 6897 |
| OR5x500-25_7 | 2.47 | 2.26 | 0.91 | 0.10 / 0.11 | 0.03 / 0.01 | 476 / 575 |
| bmilplib_410_10 | 2.40 | 1.38 | 0.58 | 0.15 / 0.09 | 0.11 / 0.08 | 85 / 87 |
| interKP-400-3-1 | 8.81 | 2.67 | 0.30 | 0.11 / 0.10 | 0.09 / 0.02 | 635 / 625 |
| xuLarge500-1 | 3.43 | 1.94 | 0.57 | 0.13 / 0.07 | 0.19 / 0.14 | 81 / 75 |
| eil33-2_0_100 | 3.49 | 2.14 | 0.61 | 0.69 / 0.43 | 0.00 / 0.00 | 17 / 17 |

CPLEX wins where single LPs are large (interKP, xuLarge, eil33, bmilplib:
root LP and SD/EF work) and loses on the pure-pair trees of many tiny warm
re-solves (2AP05, enigma), where its per-solve overhead and the HiGHS-only
node-LP fast lanes (`optimizeLpNodeResolve`, frozen random vectors, carried
densities) decide, and where the trees also grow (1.2-1.5x nodes: a
different vertex on degenerate faces, the documented seed sensitivity). Not
a gate.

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
  1.85x slower. The default build with `-DHBS_PAD=32` reproduces 21.3 s.
  The PR build with `-DHBS_PAD=16` gives 18.5 s.
- **Fix.** `highs/CMakeLists.txt` compiles `util/HighsSparseMatrix.cpp`
  with `-falign-loops=32` on x86. The loop then starts on a 32-byte
  boundary and cannot straddle a 64-byte one whatever is linked before
  it. The arithmetic is unchanged: the flag affects code layout only.
  Scope: it is set in the `FAST_BUILD` branch and reaches the `highs`
  target (the default build, the one the bilevel solver and the benchmarks
  use); the legacy `NOT FAST_BUILD` `libhighs` target, the meson build and
  the bazel build do not get it.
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

| Build | Result |
|---|---|
| Default (`LP_IFACE_CPLEX=OFF`) | full `ctest` 281/281; `ctest -R hbs --no-tests=error` 113/113, including `hbs_lp_backend_cplex_refused`; each `[lp_iface]` case on its own (56; 57 after the review follow-ups) |
| `LP_IFACE_CPLEX=ON` | full `ctest` 286/286; `ctest -R hbs` 118/118, including the six `hbs_*_lp_backend_cplex*` cases (one at `-j 2`); each `[lp_iface]` case on its own (63, the conformance cases on both backends; 64 after the review follow-ups) |
| Every stage 5b commit | builds `highs-bilevel-bin`, `highs-bin` and `unit_tests` in both configurations |
| Default behaviour | `-j 1`, OFF build against 1a49a15b7f: 2AP05-1, enigma-0.500000, interdiction40-7 identical (deterministic fields and full logs except wall-clock lines) |

New cases: `LpIfaceBackendOption` (default, refusals, lower-casing, a MIP on
each available backend with the same optimum, per-instance choice, one
CPLEX thread by default and in a clone), `LpIfaceConformanceRowwiseHighsLp`,
and (review follow-up) `LpIfaceConformanceBarrierNoSpuriousCutoff`.

After the review follow-ups (fe0b4e8fae .. 658eacd73f) the suites were
re-run with the same counts (full `ctest` 281 / 286, `-R hbs` 113 / 118),
`--lp-backend highs` vs `cplex` at `-j 1` on 2AP05-1 and eil33-2_0_100
agree (and the CPLEX runs are identical to the ones before the cutoff fix:
no node LP stops on an objective limit there), and the OFF build at `-j 1`
is still identical to 1a49a15b7f on 2AP05-1.
Neutrality grep: unchanged from stage 5a.

### CPLEX tuning

Branch `perf/cplex-lp-tuning`, four backend-local commits on top of the
stage 5b head with the HiGHS layout fix (0b47637236; first measured on
1241fc4cff); no header outside `CplexLpBackend`, no neutral
type and no HiGHS code changed.

**Profile.** `sample` on the Mac (2AP05-1, enigma-0.5) plus a scratch copy
of the backend that timed every CPLEX call (never committed). Before
tuning, 2AP05-1 spent 75 % of its run inside `solveNative`; a 0-iteration
warm dual re-solve cost about 30 us of a node LP with 70 rows. A
stand-alone loop of `CPXdualopt` on an unchanged 46-row LP took 24 us
per call, and half of every call was one binary search: CPLEX walks its
whole parameter table (426 entries, a binary search each) to list the
changed parameters at the start of every optimization, output channel or
not. The other measured per-solve costs, in decreasing order:
`CPXgetdblquality` (263,000 calls on 2AP05-1, about 10 % of the run: four
per solve, because the node LP asks `currentSolveState` right after the
solve and that queried CPLEX again), `CPXchgsense` on every row-bound
edit (it drops the factorization even with the same sense; a rhs or range
change keeps it), then the per-request parameter scope, `CPXgetdettime`,
basis get/set and `CPXchgbds` (each well under 1 %). The interrupt callback
is installed only for solves with a flag, which no node or λ-cleanup solve
passes; presolve is already off for node LPs; `ADVIND` is untouched.

**Changes** (each kept the `[lp_iface]` cases green in both builds, every
case run on its own, and `ctest -R hbs` 113 OFF / 118 ON):

| Commit | Change | Effect |
|---|---|---|
| 0184898906 | `CPX_PARAM_PARAMDISPLAY = 0` in the constructor (clones copy it) | The 46-row loop: 24 us -> 1.7 us per re-solve. Display only: deterministic time and the whole search path are unchanged (same nodes, iterations and ticks on all 8 instances below). 0.87x wall geomean on its own |
| 9464261851 | Row-bound edits write the sense only for rows whose sense changes, the rhs only where it changes, the range only for rows that are or were ranged | An edit that keeps the sense keeps the factorization (`LpIfaceCplexRowEditFactorization`); `hasFactorization` doc updated. Path-changing (different pivots after a kept factorization). The sense changes left are real: on 2AP05-1 and general30 all of them are `'L'` <-> `'E'` (row-active pair branching pins a row to equality), 19,000 on 2AP05-1 |
| 11024cbf23 | `currentSolveState` returns the scalars kept from the solve's `fillResult` until the next mutating call | Removes two thirds of the quality queries; `LpIfaceCplexLiveSolveState` checks kept = re-queried on optimal, infeasible and unbounded LPs |
| 298ae7c6db | For an **optimal** basic solution the maximum primal and dual infeasibility are computed from the fetched vectors and the basis (reduced cost against basis status; a row's logical is `+e_i` or `-e_i` by sense); other stops keep `CPXgetdblquality` | About 7 % of a pure-pair run. On 170,000 optimal solves of six instances the dual values were identical to CPLEX's and the primal ones within 4e-9 (CPLEX recomputes `A x`, the slacks come from its basic solution). Not used for other stops: after an objective-limit stop CPLEX's primal measure is not the plain violation of the returned point (0 where the point violates a bound by 0.66) |

Review follow-ups (after the measurements below; each checked by the
CPLEX tests and a before/after run on 2AP05-1 and enigma-0.5):

| Commit | Change |
|---|---|
| 2d4cde5937 | `setBasis` of the basis CPLEX already holds (the converted statuses equal `CPXgetbase`'s) copies nothing, so the factorization and CPLEX's own pricing norms survive (464 of 13,378 `setBasis` calls on 2AP05-1, 2,931 of 27,790 on enigma-0.5 were such reinstalls); a payload is not copied over CPLEX's current norms (`LpIfaceCplexSameBasisReinstall`) |
| 40aedfc85a | The dual infeasibility maximum is computed from the vectors at every stop with a basic solution, not only optimal ones: bit-identical to `CPXgetdblquality` on 166,000 solves of seven instances, 40,000 of them non-optimal; the primal maximum of a non-optimal stop stays CPLEX's |
| d5b1241f13 | The root race is exception safe: lane work and thread starts are guarded (an error result instead of `std::terminate`), an RAII joiner stops and joins every thread on every exit |

**Tuning gain** (motherbase, i7-11700K, pinned binaries, `-r lp-lp -j 1
-t 300`, three jobs at a time on separate physical cores, arms alternating
per instance, three repetitions, median wall; every run optimal with the
same objective). `pd only` is 0184898906 alone (search path identical to
untuned); `highs` is `--lp-backend highs` from the tuned binary:

| Instance | highs | untuned | pd only | tuned | tuned / untuned | tuned / highs | nodes highs / untuned / tuned |
|---|---|---|---|---|---|---|---|
| 2AP05-1 | 2.64 | 4.04 | 2.67 | 2.77 | 0.69 | 1.05 | 19853 / 23578 / 28549 |
| enigma-0.5 | 6.89 | 8.26 | 5.62 | 5.00 | 0.61 | 0.73 | 40141 / 47267 / 47267 |
| general30-10-2 | 2.52 | 3.22 | 2.68 | 2.30 | 0.71 | 0.91 | 5617 / 6772 / 6665 |
| OR5x500-25_7 | 2.90 | 2.49 | 2.38 | 2.17 | 0.87 | 0.75 | 477 / 569 / 569 |
| bmilplib_410_10 | 2.52 | 1.75 | 1.70 | 1.65 | 0.94 | 0.65 | 85 / 87 / 87 |
| interKP-400-3-1 | 4.78 | 3.00 | 2.88 | 2.70 | 0.90 | 0.56 | 623 / 591 / 635 |
| xuLarge500-1 | 3.64 | 2.59 | 2.55 | 2.54 | 0.98 | 0.70 | 81 / 75 / 75 |
| eil33-2_0_100 | 4.43 | 2.30 | 2.29 | 2.22 | 0.97 | 0.50 | 17 / 17 / 17 |
| geomean | | | 0.87x | 0.82x | | 0.71x | |

Untuned CPLEX was 0.87x HiGHS on these eight (1.53x on 2AP05-1, 1.20x on
enigma-0.5, 1.28x on general30); tuned it is 0.71x and loses only
2AP05-1, by 5 %, with 44 % more nodes than HiGHS.

**Larger LPs** (same box and protocol, one repetition, `-t 300`, the
tuned binary with `--lp-backend highs` and `cplex`). 30 instances picked
by presolved model size (2e4 to 5e6 nonzeros) and root-LP share from the
curated 434 plus interKP-400 from the full collection: miplib-based
general bilevel (n3seq24, bab, ex9/ex10, sing, satellites2,
supportcase19, air04, eil33/eilA101, s250r10, neos-631710, co-100, nw04),
xuLarge500-1000, bmilplib_460_1, interKP-400 and OR5/OR30.

| | HiGHS | CPLEX |
|---|---|---|
| Solved (optimal + infeasible) | 24 | 23 |
| Lost / gained | | ex10_50_50 lost (root LP not finished in 300 s) / none |
| Status or objective disagreements | | none (23 common; satellites2 -29.99949 vs -30 is inside the 0.01 % gap, as in stage 5b) |
| Shifted geomean, shift 1, 23 common | 13.21 s | 8.99 s (0.68x) |
| Shifted geomean, shift 10 | 15.82 s | 11.26 s (0.71x) |

| Instance | HiGHS s | CPLEX s | ratio | root s HiGHS / CPLEX | nodes |
|---|---|---|---|---|---|
| n3seq24_0_100 | 235.2 | 19.1 | 0.08 | 223.9 / 9.6 | 1 / 1 |
| ex9_0_100 | 24.1 | 6.3 | 0.26 | 21.4 / 3.7 | 1 / 1 |
| n3seq24_50_50 | 32.8 | 8.7 | 0.27 | 25.5 / 1.4 | 1 / 1 |
| ex10_0_100 | 83.9 | 28.9 | 0.34 | 79.6 / 22.5 | 1 / 1 |
| satellites2-40_50_50 | 9.7 | 4.2 | 0.43 | 8.9 / 3.4 | 1 / 1 |
| eil33-2_0_100 | 4.5 | 2.2 | 0.50 | 2.4 / 1.3 | 17 / 17 |
| sing44_0_100 | 10.1 | 5.7 | 0.56 | 7.1 / 2.7 | 1 / 1 |
| interKP-400-100-3-1 | 4.8 | 2.8 | 0.58 | 1.7 / 1.0 | 623 / 635 |
| bab6_0_100 | 18.7 | 11.3 | 0.60 | 15.0 / 7.6 | 1 / 1 |
| interKP-400-100-5-1 | 4.3 | 2.8 | 0.65 | 1.3 / 0.9 | 670 / 555 |
| sing326_0_100 | 9.0 | 5.8 | 0.65 | 6.2 / 3.1 | 1 / 1 |
| xuLarge500-1 | 3.9 | 2.7 | 0.69 | 1.7 / 1.5 | 81 / 75 |
| xuLarge700-9 | 7.5 | 5.6 | 0.74 | 3.0 / 3.1 | 65 / 49 |
| xuLarge900-9 | 11.8 | 8.9 | 0.75 | 5.4 / 4.9 | 41 / 42 |
| OR5x500-0.25_7.dat-100 | 2.9 | 2.2 | 0.77 | 1.1 / 0.7 | 477 / 569 |
| bmilplib_460_1 | 2.4 | 1.9 | 0.78 | 1.4 / 1.2 | 11 / 9 |
| xuLarge1000-3 | 15.1 | 12.8 | 0.85 | 7.1 / 6.2 | 113 / 118 |
| satellites2-40_0_100 | 4.9 | 4.5 | 0.91 | 3.8 / 3.4 | 1 / 1 |
| bab2_0_100 | 26.4 | 24.9 | 0.94 | 20.1 / 18.1 | 1 / 1 |
| xuLarge1000-1 | 15.0 | 16.1 | 1.08 | 7.5 / 10.4 | 72 / 71 |
| supportcase19_50_50 (infeasible) | 62.8 | 70.0 | 1.12 | 43.0 / 51.0 | 1 / 1 |
| air04-0.100000 | 11.1 | 17.2 | 1.55 | 7.1 / 5.0 | 261 / 1073 |
| ex9_50_50 | 20.1 | 177.3 | 8.84 | 18.4 / 175.6 | 1 / 1 |
| ex10_50_50 | 85.2 | time limit | | 80.9 / 296.2 | 1 / 0 |

Time limit on both (root s HiGHS / CPLEX; nodes): OR30x500-0.25_2.dat-50
(2.6 / 1.6; 81,493 / 120,127), co-100_0_100 (85 / 58; 11 / 645),
eilA101-2_0_100 (59 / 106; 6 / 282), neos-631710_0_100 (221 / 41; 2 /
849), nw04-0.500000 (21 / 18; 20 / 1,688), s250r10_0_100 (90 / 31; root
LP done, no node). On CPLEX the root LP finishes sooner on 4 of the 6 and
the search gets far deeper in the same 300 s.

The gain comes from the root LP: on most single-node instances it is the
whole difference. The exceptions are two cold root LPs, ex9_50_50 and
ex10_50_50 (dually degenerate KKT models; LP presolve is on for both
backends, see the follow-up below): CPLEX's default dual pricing takes
136 s on ex9_50_50 on the Mac against HiGHS's 15 s. Full steepest edge
(`CPX_PARAM_DPRIIND = 2`) brings it to 47 s and ex10_50_50 to 199 s.
The root race (M8) runs on CPLEX since the
[neutral race](#root-race-on-the-interface); its `-j 2` / `-j 4` results
are in the follow-up.

**Measured and not adopted:**

- `kDefault` warm re-solves by `CPXdualopt` instead of `CPXlpopt` (the
  λ-cleanup and the auxiliary LPs). `CPXlpopt`'s automatic choice is not
  plain dual simplex on these warm starts (different iteration counts;
  after cost-only changes primal is the natural choice): λ-cleanup time
  per call -5 to -17 % on 2AP05-1, enigma, eil33 and xuLarge500, +3 % on
  general30. Mixed, small and path-changing.
- Global pricing, scaling and perturbation (`DPRIIND` 1, 2, 3, 5;
  `SCAIND` -1, 1; `PERIND` 1) over six instances: none consistently
  better. Devex (5) halved interKP-400's dual simplex time and matched
  elsewhere except 2AP05-1 (more nodes); no scaling (-1) and aggressive
  scaling (1) were worse on most. Path-changing on pure-pair trees whose
  node counts swing tens of percent by seed alone, so eight instances
  cannot decide them.
- Steepest edge for cold dual solves only (the ex9/ex10 root LPs above):
  promising, not validated over a set; it also changes the root vertex.
- Skipping the per-request parameter scope (`TILIM`, `OBJULIM`, `OBJLLIM`
  get/set/restore): about 0.2 us per solve; not restoring would leak them
  into `clone()`'s copied parameters.

### Root race on the interface

The M8 root race (`HighsLpRelaxation::runRootRace`, design and history in
[root_lp_racing.md](root_lp_racing.md)) no longer reaches a raw solver.

| Piece | Form |
|---|---|
| Lanes | `createLpSolver(lpsolver->kind())`, configured with the relaxation's `lp_settings_` (output off, `kFixed` threads); on HiGHS also `setEntry(kRun)`, `setBarrierSolver(ipx / hipo)`, `applyRelaxationTuning` and an IPM-phase clock through `setCallbackChain` |
| Lane sets | HiGHS `ipx,hipo`, other backends `barrier,primal` (`HBS_ROOT_RACE_LANES` overrides); availability by capability (`HighsLpBackend::barrierSolverAvailable` for HiPO) |
| Model | `getModel` before the dual starts; each lane `loadModel`s it on its own thread after the grace |
| Lane solve | `kCold`, `kBarrier` + `crossover = kOn` or `kPrimalSimplex`, the dual's cutoff, the remaining wall clock, `interrupt` = the lanes' stop flag |
| Dual | the relaxation's own solve with `interrupt` = the dual's stop flag (raised by a winning lane) |
| Deadline | the launcher thread raises the lanes' flag when the MIP clock passes its limit |
| Verdict, log | `LpSolveResult` statuses and counts (`lpStatusToString`) |
| Winner | `getBasis` from the lane, `setBasis` on the relaxation, warm re-solve |
| Threads | the dual keeps its thread; the multithreaded lane (HiPO / CPLEX barrier) takes the spare threads left after the single-thread lanes |

`-j 1` never enters the race: the HiGHS `-j 1` path is bitwise unchanged
(deterministic report fields identical to the previous head on 2AP05-1,
enigma-0.5, interdiction40-7, eil33-2_0_100 and general30-10-2, OFF build).

### Threads, the ex9/ex10 root LPs and the race (follow-up)

Measured on motherbase after rebasing onto 0b47637236 (the HiGHS layout
fix); pins `base2-0b4763723` (untuned) and `head-72b4d6774`.

**Threads at `-j 1`.** Every CPLEX instance starts at `THREADS = 1`;
`kSerial` / `kFixed` set it per solve; `parallel = on` no longer writes
CPLEX's automatic 0 (ce49a3f33c -> b3ac640fae, `LpIfaceCplexThreadPolicy`).
CPLEX's barrier and `CPXlpopt` (concurrent when `THREADS > 1`) at 1 thread:
user+sys CPU / wall 1.00 on the ex9 root LPs. Without `taskset`, sampling
`/proc/<pid>/task` every 0.2 s:

| Instance | backend | CPU / wall | threads seen / running at once |
|---|---|---|---|
| ex9_50_50 | HiGHS | 1.000 | 1 / 1 |
| ex9_50_50 | CPLEX | 0.999 | 1 / 1 |
| 2AP05-1 | HiGHS | 0.996 | 1 / 1 |
| 2AP05-1 | CPLEX | 0.989 | 1 / 1 |
| xuLarge1000-1 | HiGHS | 1.000 | 2 / 1 |
| xuLarge1000-1 | CPLEX | 0.998 | 2 / 1 |

All 330 `-j 1` runs of the campaigns below: CPU / wall 0.97-1.00.

**ex9_50_50 and ex10_50_50: the root cause.** At `-j 1` both backends
solve the root LP once, cold, by dual simplex, with LP presolve on (the
relaxation's configured `presolve`; HiGHS `calledOptimizeModel` and CPLEX
`PREIND = 1` alike) and the same presolved size (ex9: CPLEX 33,679 x
8,480, HiGHS 33,674 x 8,476). There are no cut-round re-solves in the
gap: the root bound is attained by the first LP (`(root bound 81
attained)`), and the trace shows one root solve per backend (the other
CPLEX solves above 0.02 s are 11-18 s auxiliary LPs on the unpresolved
model, stopped by their work limits). The difference is the dual simplex
itself on a dually degenerate LP:

| Root LP (dumped, solved alone, 1 thread) | iterations | s |
|---|---|---|
| ex9_50_50 HiGHS dual (presolve on / off) | 12,451 / 15,301 | 17.4 / 23.7 |
| ex9_50_50 CPLEX dual, automatic pricing (= devex, identical run) | 347,028 | 186 |
| ex9_50_50 CPLEX dual, presolve off | 136,339 | 369 |
| ex9_50_50 CPLEX dual, steepest edge (`DPRIIND` 2 / 3 / 4) | 75,265 / 76,049 / 530,099 | 57 / 100 / 276 |
| ex9_50_50 CPLEX dual, forced perturbation (`PERIND` 1, `EPPER` 1e-4) | 329,945 | 154 |
| ex9_50_50 CPLEX primal / barrier+crossover | 29,783 / 12 IPM | 22 / 39 |
| ex10_50_50 HiGHS dual | 26,009 | 55 |
| ex10_50_50 CPLEX dual automatic / steepest edge | > 600 s / 183,392 | > 600 / 321 |
| ex10_50_50 CPLEX primal / barrier+crossover | 117,532 / 8 IPM | 458 / 175 |

CPLEX's iteration log shows the mechanism: ex9's dual objective is 77
(the LP optimum) after 1,571 iterations, ex10's 100 after 984; CPLEX then
reports "Perturbation started" and spends the remaining 345,000 (ex9) and
more than 220,000 (ex10) iterations on degenerate pivots, the dual
objective creeping by about 1e-9 per pivot. HiGHS perturbs costs from
the start and prices by dual steepest edge, and finishes in 12-26 k
iterations. No setting mismatch: same presolve, same request, no basis,
no hints at the cold root. ex10 is the same case at twice the size.

**Cold steepest edge, measured and rejected.** A backend rule "dual
simplex without a basis prices by steepest edge unless `DPRIIND` was
set" (`exp2` pin, A/B in one binary): ex9_50_50 167 -> 64 s, but ex9_0_100
6.8 -> 10.0 s, supportcase19_50_50 68 -> 199 s, ex10_0_100 28 -> 32 s, and
ex10_50_50 still at the time limit. Large-LP set: 23 / 23 solved,
shifted geomean 1.03x (worse) at shifts 1 and 10; the 8 tuning instances
0.99x. Not committed. At `-j 1` CPLEX keeps losing these two instances;
at `-j >= 2` the race below covers them.

**Tables after the rebase** (`-j 1`, same protocol as above):

| Instance | untuned | tuned | HiGHS | tuned / untuned | tuned / HiGHS |
|---|---|---|---|---|---|
| 2AP05-1 | 3.99 | 2.74 | 2.57 | 0.69 | 1.07 |
| enigma-0.5 | 8.21 | 5.01 | 6.72 | 0.61 | 0.75 |
| general30-10-2 | 3.23 | 2.30 | 2.48 | 0.71 | 0.93 |
| OR5x500-25_7 | 2.49 | 2.19 | 2.83 | 0.88 | 0.77 |
| bmilplib_410_10 | 1.73 | 1.70 | 2.53 | 0.98 | 0.67 |
| interKP-400-3-1 | 3.04 | 2.69 | 4.73 | 0.88 | 0.57 |
| xuLarge500-1 | 2.58 | 2.50 | 3.72 | 0.97 | 0.67 |
| eil33-2_0_100 | 2.29 | 2.18 | 4.50 | 0.95 | 0.48 |
| geomean | | | | 0.82x | 0.72x |

Large-LP set, HiGHS vs tuned CPLEX: 24 vs 23 solved (ex10_50_50 lost),
no status or objective disagreement, shifted geomean on the 23 common
0.68x (shift 1) and 0.72x (shift 10).

**Race at `-j 2` and `-j 4`** (one job at a time, `taskset` on 2 / 4
physical cores, `-t 300`, `-V`). The neutral HiGHS race against the old
raw-`Highs` race (`base2` pin) on 12 root-heavy instances: the same
statuses, objectives, winners (IPX on ex9/ex10/neos-631710/s250r10, dual
elsewhere) and wall times within 2 % (shifted geomean 1.004x, 9 common
solved). HiGHS vs CPLEX, both racing:

| Instance | j | HiGHS s | CPLEX s | root LP winner (s) HiGHS / CPLEX | CPU / wall HiGHS / CPLEX |
|---|---|---|---|---|---|
| ex9_50_50 | 2 | 24.9 | 38.6 | IPX (8.4) / barrier (37.5) | 1.50 / 1.94 |
| ex10_50_50 | 2 | 33.9 | time limit | IPX (31.3) / barrier (158.6) | 1.89 / 1.55 |
| ex9_0_100 | 2 | 11.9 | 5.3 | IPX (8.5) / dual (2.4) | 1.75 / 1.45 |
| ex10_0_100 | 2 | 33.8 | 20.9 | IPX (30.4) / barrier (10.0) | 1.86 / 1.71 |
| n3seq24_0_100 | 2 | 68.6 | 20.6 | | 1.85 / 1.29 |
| n3seq24_50_50 | 2 | 29.3 | 7.7 | | 1.73 / 1.02 |
| bab2_0_100 | 2 | 23.7 | 14.9 | dual (16.7) / barrier (8.9) | 1.68 / 1.52 |
| sing326_0_100 | 2 | 7.1 | 4.7 | dual / dual | 1.52 / 1.28 |
| supportcase19_50_50 (infeasible) | 2 | 55.0 | 21.6 | | 1.37 / 1.09 |
| s250r10_0_100, neos-631710_0_100, co-100_0_100 | 2 | time limit | time limit | | 1.17-1.63 / 1.16-1.67 |
| ex9_50_50 | 4 | 24.9 | 22.2 | IPX (8.4) / barrier (21.1) | 1.61 / 3.67 |
| ex10_50_50 | 4 | 33.9 | 284.2 | IPX (31.1) / barrier (97.4) | 1.88 / 2.05 |
| ex10_0_100 | 4 | 33.8 | 26.7 | IPX / dual | 1.87 / 2.56 |
| n3seq24_0_100 / _50_50 | 4 | 68.6 / 29.3 | 18.8 / 7.7 | | 1.85 / 2.05, 1.74 / 1.06 |

`-j 2`: 9 vs 8 solved (ex10_50_50: CPLEX's barrier wins its root at 158 s,
then the limit), shifted geomean on the 8 common 0.53x (shift 1) and
0.54x (shift 10). `-j 4`: 5 vs 5 of 6, 0.86x / 0.96x. CPU / wall never
exceeds the `-j` count (at most 1.94 at `-j 2`, 3.67 at `-j 4`). The race
turns CPLEX's two `-j 1` losses into a 1.5x loss (ex9_50_50, `-j 2`) and
a win (`-j 4`), and ex10_50_50 into a solve at `-j 4`; its barrier with
crossover stays 3-5x slower than IPX on these two roots. A CPLEX lane's
wall cannot be split into IPM and crossover (no IPM-phase callback), so
its `-V` line shows the whole wall as IPM.

### Limitations and open questions

1. **The unit is approximate on CPLEX.** One constant, an order-of-magnitude
   per-solve spread, size-dependent; CPLEX also counts a start-up HiGHS does
   not. Budgets keep their order of magnitude, not their value. Re-tuning
   budgets per backend (or an affine charge) is a separate task, best done
   with a matched sweep on the benchmark machine.
2. **Barrier has no calibration.** HEkk ticks count no barrier work; on CPLEX
   a barrier solve's units are its whole cost.
3. **Defaults on CPLEX are looser** (1e-6 against HiGHS's 1e-7) on the
   unpinned sites; sound by the arguments above, but whether pinning helps
   strength is untested.
4. **HiGHS-only fast lanes** (node-resolve entry, frozen random vectors,
   carried densities/DSE weights) have no CPLEX counterpart; CPLEX's own
   concurrent optimizer is not used. The root race runs on CPLEX since the
   [neutral race](#root-race-on-the-interface) (barrier and primal lanes).
5. **M7 and the dual completion (B14)** do not fire on the control set;
   both were exercised on CPLEX only by the review's forced runs (site
   coverage table), not by a registered test.
6. **The follower response depends on the optimal vertex chosen.** Where
   the follower has alternative optima, the two backends can return
   different optimal vertices. The user-heuristic `follower_response` on
   tree-25_1-3-3_001 returns a vertex with F = 16 on CPLEX against F = 21
   on HiGHS; the CPLEX vertex violates an upper-level row, greedy refuses
   it, and the review driver's `primal` / `primaldeadline` heuristics find
   nothing on that instance with `cplex`. Both answers are follower
   optima, so this is a legitimate semantic difference, not a defect: any
   heuristic or user code built on one follower response inherits the
   vertex choice of the backend.
7. **Not measured on the benchmark machine** or under the evaluation repo's
   methodology: the stage plan's matched sweep remains open. CPLEX builds
   are local only (licensing).

## Open questions

1. **CPLEX ranged rows and slack sign.** Resolved in stage 5a (fixture
   tests): `'R'` `CPX_AT_LOWER` / `CPX_AT_UPPER` are `kLower` / `kUpper`;
   the logical is `-e_i` in CPLEX's `B` for `'G'` and `'R'` rows and `+e_i`
   for `'L'` and `'E'`, and the backend corrects the sign
   ([Stage 5a](#stage-5a-cplex-backend), "Verified conventions").
2. **CPLEX interrupt.** Resolved in stage 5a: `CPXsetterminate` on a
   backend-owned `volatile int`, set before the call for a preset flag, plus
   a legacy LP callback that polls the atomic once per iteration. No
   watcher thread. Latency about 0.5-1 ms (simplex), 1-4 ms (barrier).
3. **CPLEX environment per instance.** Resolved in stage 5a: one
   environment per instance (0.7 ms for the process's first, 0.03 ms after;
   200 at once accepted by the licence); `clone()` opens its own.
4. **Work-unit calibration.** Resolved in stage 5b: one constant, 3.2e-6
   CPLEX deterministic ticks per unit, from 1,356 replayed node and
   auxiliary LPs; per-solve spread about 20x (p10..p90), size-dependent, and
   CPLEX counts a start-up HiGHS does not
   ([Stage 5b](#calibration-of-the-work-unit)). Stage 5a's first measurement:
   about 1.25e-6 CPLEX deterministic ticks per HEkk tick (geometric mean over
   9 cold check LPs), with an 8x spread (0.49e-6 to 4.1e-6).
5. **`LpBasis` conversion cost.** Resolved in stage 2: node bases are
   stored as `LpBasis` ([Stage 2](#stage-2-node-lp-on-the-interface),
   decision 3).
6. **M7 IPM recovery.** Resolved in stage 2: migrated as a second
   instance ([Stage 2](#stage-2-node-lp-on-the-interface), decision 4).
7. **Interaction with PR #23 and the copied-HEkk engine.** A bilevel-owned
   dual simplex becomes a third backend (`kHighsEngine`) behind the same
   interface, with the old draft's epoch and handoff rules. It is not
   scheduled; the hunk audit of the existing simplex divergence remains its
   prerequisite.
8. **Backend defaults on the repair LP and the EF.** Both run with the
   backend's default dual feasibility tolerance (HiGHS 1e-7; CPLEX's
   `EPOPT` default is 1e-6) and seed (Stage 4a, decision 3). This is a
   strength calibration, not a correctness question (stage 4a review):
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

   Resolved for soundness in stage 5b: the CPLEX defaults (1e-6 / 1e-6) are
   looser than HiGHS's, which moves these sites in the safe direction, and
   no pin was added ([Stage 5b](#tolerances-on-cplex-open-question-8));
   whether a pin pays in strength is left to a matched sweep.

Related: [lp_groundwork.md](lp_groundwork.md),
[node_lp_fast_lanes.md](node_lp_fast_lanes.md),
[root_lp_racing.md](root_lp_racing.md),
[parallel_tree_search.md](parallel_tree_search.md),
[determinism.md](determinism.md),
[solver_options.md](solver_options.md),
[measured_negatives.md](measured_negatives.md).

## Node engine composite

The default `highs` backend is a composite (R142): `PinlpBackend` owns the
`pinlp` dual simplex, which answers certain hinted requests, and one
standard backend, the tuned HiGHS adapter `HighsLpBackend`, which answers
everything else. Selection: `createLpSolver(kind, LpNodeEngine)`, from the
HiGHS options `lp_backend` and `lp_node_engine` (`lpNodeEngineFromOptions`;
CLI `--lp-node-engine`); `choose` is `pinlp` over `highs` (`HBS_PIN_NODE_LP=0`,
the study alias, makes it `none`) and `none` elsewhere; pinlp runs over
`highs` only for now. The MIP builds the composite only for LPs that carry
routed hints; its other interface LPs are built on the backend alone. Selecting `highs-upstream` or `cplex` builds
those backends alone, so the specialised solver is off at every site, the
face LP included. The composite reaches its standard backend only through
`LpSolverInterface` (the composition surface above): bootstrap (a standard
optimum seeds the engine), fallback, the queries the engine does not serve,
and the model, which the engine reads through the zero-copy views. This
section is the interface contract of the routes; the composite's mechanics
(which requests the engine accepts, seeding, the edit log, kept starts, the
effort charge, the report) are in [pin_node_lp.md](pin_node_lp.md), the
engine's own contract in [pin_engine_design.md](pin_engine_design.md).

**Contract for callers.**

- **Hints choose, never change, the result.** A request reaches the
  specialised solver only through its hints: `kLpHintBilevelPairTree`
  (pair-tree nodes and their separation re-solves) and `kLpHintComplProbe`
  go to the node route, `kLpHintBilevelCleanup` (with the class marker
  `kLpHintFaceLp` for the face LP) to the cleanup lane. Which contexts set
  which hint, with their switches, is tabulated in
  [pin_node_lp.md](pin_node_lp.md#13-routes-and-selection). Any request the
  route does not take is solved natively; unknown hints are ignored, as for
  every hint.
- **Results.** A routed answer is one of Optimal, ObjectiveCutoff (verified
  Lagrangian bound), Infeasible (verified Farkas ray; `getFarkasRay`
  returns it), IterationLimit, TimeLimit, with a valid basis; the result
  contract is the native one, certificates included.
- **Fallback in the same call.** When the specialised solver declines, the
  request is solved natively in the same `solve()`, warm from its basis;
  `LpSolveResult::route` is then `kStandardAfterDecline`. Iteration and
  time budgets are not reset: the declined attempt's pivots and time are
  deducted first, and the result's `simplex_iterations`, `work` and
  `seconds` include both parts. Requests with a finite work limit or work
  deadline are not routed.
- **Effort.** `effort()` stays in native ticks: native work plus the
  specialised solver's charged work, clamped to the adapter's native ticks
  per iteration ([pin_node_lp.md](pin_node_lp.md#48-effort-charge)).
- **Capabilities** are the same with and without the route. Tableau and
  basis queries (`basicHeader`, `basisInverseRow`, `tableauRow`,
  `tableauColumn`) are served from the specialised solver's factor while
  its state is current; it exports no edge weights; raw `Highs` access on
  the standard adapter first synchronises the native state through the
  delegate-owner hook (mutable access drops the specialised solver's state
  and checkpoints).
- **Identity and payload.** The composite's `kind()` is `kPinlp`, a kind
  for identity and payloads only (`lpBackendFromString` does not accept it,
  `createLpSolver` does not build it; `PinlpBackend::from()` checks it).
  Backend-specific set-up reaches the standard backend through
  `standardSolver()`; the MIP's second instances of "the same backend"
  (the IPM recovery LP, the root race lanes) and the race's lane list use
  `standardSolver()->kind()`: the factory builds for that kind what it
  builds for the relaxation (the composite again, by default, whose engine
  never answers their unhinted solves), as before the composite had a kind
  of its own.
- **State.** The specialised solver's states, checkpoint cache and basis
  tags (in the `LpBasis` payload under `kPinlp`, `tags[0] <= -2`, which no
  standard backend's own payload uses) are private to the composite. A
  basis forwarded to the standard backend is relabelled with that
  backend's kind, so it keeps the tag in its basis; the MIP's
  `HighsBasis` store keeps `kPinlp` tags in the same slots as HiGHS
  payloads (`HighsLpBackend::toHighsBasis`) and returns them as `kHiGHS`;
  the composite reads tags under `kPinlp` and under its standard
  backend's kind. `clone()` clones the standard backend
  and copies the route switches, never engine state; concurrent instances
  share nothing.

**Neutral surface** (`LpSolverInterface`; every entry has a default, so
other backends behave as before):

| surface | meaning | default (any backend) |
|---|---|---|
| `LpSolveResult::route` | `kStandard`, `kSpecialised` (the hinted solver answered), `kStandardAfterDecline` | `kStandard` |
| `routesHints(hints)` | solves carrying all these hints may be answered by a specialised solver (the route is configured on), so a caller may skip a route's bookkeeping | `false` |
| `saveIterateForHints(hints)` | `saveIterate()` held by the solver that answers `hints`; seeds it from the last native optimum if needed | `kWarning`, nothing saved |
| `hintedIterateSaved()` | that checkpoint is still held (edits that invalidate it, raw access or a reload drop it) | `false` |
| `leaveHintedRoute()` | the caller stops hinting; the next solve continues from the standard solver's own iterate (no basis hand-over); a hinted checkpoint stays | no-op |
| `deferDualExport()` | the caller reads the primal values of the last solve and may not read its duals; a lazy backend may postpone the dual export to the first `colDuals()` / `rowDuals()`, which return what an immediate export would have | no-op |
| `keepStart(tag)` | a later `preferStart` may name the state this tag (`LpStartTag`, from the basis) came from; the backend may keep it and may set `tag.holder`, after which the state is released once every copy of the tag is gone | no-op |
| `releaseStart(tag)` | the node that named the state is gone | no-op |
| `preferStart(tag)` | the next node solve may start from the named state if the backend still holds it and judges it the better start; that solve ends the keep | no-op |
| `retainedBytes()` | bytes of solver state retained for later solves (checkpoint caches, kept starts), each shared object once; readable from another thread | `0` |

**Composition surface** (R142; for a composite backend that answers some
solves with a specialised solver over a standard backend it owns; every
entry has a default):

| surface | meaning | default |
|---|---|---|
| `solveDefaults()` | `LpSolveDefaults`: primal and dual tolerance, iteration limit, time limit and add-time drop threshold a solve uses where its request sets none | dual tolerance; the rest unknown / none |
| `resolvedMethod(m)` | the method a solve with `m` runs (`kDefault` resolved) | `m` |
| `nativeStatusCode(s)` | the backend's raw status code for outcome `s` | `-1` |
| `standardSolver()` | the standard backend of a composite; `HighsLpBackend::from` and `CplexLpBackend::from` look through it | `this` |
| `nativeSolveRequired()` | the next solve must be the backend's own (an armed trace or callback, crossed bounds) | `false` |
| `addExternalEffort(w)` / `ownEffort()` | book a specialised solver's work into this backend's clock / the clock without it | refuse / `effort()` |
| `setDelegateOwner(o)` / `onDelegateEvent(e)` | the composite owning this backend hears of backend-specific option changes, model loads and raw hand-outs of the native solver (`LpDelegateEvent`); for a raw hand-out it may ask for a native re-solve first | no owner / `false` |

The start calls choose starts only: they never change what is optimal,
though on a degenerate LP another start may end at another optimal basis.
`HighsMipSolverData::memoryStop` adds `retainedBytes()` over the workers'
LPs to the open-node estimate it compares with `mip_max_tree_memory`.

**Callers.** The complementarity probe uses the hinted checkpoint for its
pass base, `route` for its engine-side bookkeeping and `leaveHintedRoute`
for the wall-mode route guard (`HighsLpRelaxation::pinProbe*`,
`ProbeRouteGuard`): probing policy expressed on the neutral surface, which
on a backend without a route reduces to the native warm chain.
`HighsLpRelaxation::pinProbeEnabled` reads the selected backend
(`lpBackendFromOptions`) before the environment switches, so on
`highs-upstream` or `cplex` the probe route and its mechanics are off
without any environment setting
([inventory](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23)).
The search keeps an `LpStartTag` per open node (`HighsNodeQueue`) and calls
the start functions at branching, queueing, pruning and take-up. No caller
downcasts to control the specialised solver; the remaining
`HighsLpBackend::from()` uses in the MIP layer are the set-up calls listed
above and the node-LP trace (`HBS_NODE_LP_TRACE`, `HBS_NODE_LP_TRACE_PROBE`).
The face LP of the branching-point strategy is an `LpSolverInterface` of the
selected backend with no raw-`Highs` path; it gets the MIP's remaining time
and the relaxation's remaining work deadline on every solve.

## Pristine upstream backend

The separate opt-in `highs-upstream` backend is documented in
[upstream_highs_backend.md](upstream_highs_backend.md). It preserves the
`highs` specialized default. Its finite work limits use a deterministic,
backend-local public-API proxy (solve admissions, simplex/IPM iterations and
IPM inner polls). This is not calibrated to HEkk ticks or CPLEX units;
`countsAllWork` is false. Cross-backend budget comparability is deferred.

## Tuned-backend node-LP features

The node-LP reoptimization stack (PR #23: capture/replay, exact cutoff
pricing, reconstruction, HEkk persistence, dual row PRICE, row-matrix
position maps) is code inside the fork's `HEkk` and `Highs`, i.e. inside
the `highs` backend. It reaches the MIP layer through this interface as
follows; no new hatch was added.

| Feature | MIP-side form | `highs` | `highs-upstream` | `cplex` |
|---|---|---|---|---|
| `HBS_EKK_PERSIST_CHECK` (and its `_CORRUPT` control) | none: internal to `HEkk` | active (defaults as in [solver_options.md](solver_options.md)) | no effect: pristine source, the instrument does not exist | no effect |
| `HBS_NODE_LP_TRACE` capture | `HighsLpRelaxation::solveTraced` arms `HighsLpBackend::setNodeLpTrace` around the recorded solves; `solveNative` records the native `Highs` call after the request's per-solve options are applied | records; `highs-node-lp-replay` replays on a raw fork `Highs` | refused at load with a warning, no file | refused at load with a warning, no file |
| λ-cleanup changed-entries updates | neutral set-form edits of only the changed bounds, costs and row sides | active; solves through `Highs::run` | active | active |
| `HBS_PROP_*`, `HBS_LAMBDA_PROBE_*` | MIP domain code, no LP call | active | active | active |

The trace records per-solve options as the backend applied them (time
limit, objective bound, simplex strategy, solver). The relaxation records
the IPM root solve, the simplex solve of `run()` and the root race's dual,
fallback and winner solves; the cut-deletion re-solve stays unrecorded, as
before. The tree marker (`setTreeLpTraceContext`) and the warm-tree
classification stay in the relaxation, which is backend-neutral.
