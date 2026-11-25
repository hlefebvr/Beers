# Simplex interface inside the `Highs` object

A `Highs` object reaches its simplex solver through one abstract class,
`BeersSimplexSolver` (`highs/lp_data/BeersSimplexSolver.h`). Today the
built-in simplex is its only implementation; the interface is the place
where a second implementation (the Beers LP engine) will answer the
object's simplex solves directly, instead of through the composite LP
backend above the object (`beers/lp_iface/`, see
[lp_solver_interface.md](lp_solver_interface.md) and
[beers_lp.md](beers_lp.md)).

## Classes

| class | file | role |
|---|---|---|
| `BeersSimplexSolver` | `highs/lp_data/BeersSimplexSolver.h` | abstract interface, non-copyable |
| `BeersSimplexSolveKind` | same | what a solve is for, as the object knows it at the call site |
| `HighsSimplex` | `highs/lp_data/HighsSimplex.{h,cpp}` | the built-in simplex (`HEkk`, `solveLpSimplex`) behind the interface |

The interface and its types carry the Beers name, while
the files sit in `highs/lp_data/` because they speak the object's types
and `Highs.h` includes the interface. The built-in HiGHS simplex
behind it is `HighsSimplex`; the engine's implementation, when it comes,
will be `BeersSimplex`.

`highs/simplex/` itself is unchanged: the built-in implementation calls
`solveLpSimplex` exactly as `solveLp` did before.

## Methods

| method | contract | built-in |
|---|---|---|
| `solve(solver_object, kind)` | solve `solver_object.lp_`; on return the object's `model_status_`, `basis_`, `solution_` and `highs_info_` are set as the built-in sets them | `solveLpSimplex`, plus the built-in simplex row of the route tally |
| `clear()` | discard all retained data; the next LP may have other dimensions | `HEkk::clear` |
| `invalidate()` | keep retained data allocated but mark it unusable | `HEkk::invalidate` |
| `setLpName(name)` | name of the LP the next solve works on (logging) | `HEkk::lp_name_` |
| `pivotThresholdAfterSolve(threshold)` | the factor pivot threshold the last solve ended with; `false` if the last solve did not set one | `HEkk::info_.factor_pivot_threshold` when initialised for a solve |
| `mayAnswerDirectly()` | whether the implementation can ever answer without the skeleton | `false` |
| `resolve(state, request)` | the implementation's whole per-solve wrapper of a warm re-solve (`Highs::resolve`); see below | the object's `run()` or `optimizeLp()` |
| `exportParts(parts, solution, basis)` | write held-back answer parts into the object; see below | never called (counted) |

### Model edits

After each edit of its LP that changes columns, rows, bounds, costs, a
coefficient or scaling, the object calls one hook, once its model and its
`HighsBasis` are edited: `lp` has the new dimensions and data. Index
collections name the edited entries; for deletions they are in the index
space before the edit (`dimension_` = the old size). A deletion mask is
valid during the call only: the object rewrites `mask_` to new indices
right after the hook, so an implementation copies it and keeps no
pointer. Added data is the tail of `lp`; the new matrix entries are passed
on their own as well, column-wise for columns and row-wise for rows,
scaled by `lp.scale_` when `lp.scale_.has_scaling` (only the built-in ever
sets that record). `onChangeCoefficient` instead gets the value as stored
in `lp`, unscaled (0 when dropped as small), and no basis: when the column
is basic the object has already marked its basis alien (`alien`,
`was_alien`). The bound hooks get the object's basis with the statuses of
the changed nonbasic entries set for the new bounds only when that basis is
valid; otherwise it is passed unchanged.

| hook | object edit | built-in |
|---|---|---|
| `onAddCols(lp, basis, new_cols)` | `addColsInterface` | extends the simplex basis by the new nonbasic columns (when the object's basis is useful), then `HEkk::addCols` |
| `onAddRows(lp, basis, new_rows)` | `addRowsInterface` | extends the simplex basis by the new basic logicals, then `HEkk::addRows` |
| `onDeleteCols(lp, deleted)` | `deleteColsInterface` | `HEkk::deleteCols` |
| `onDeleteRows(lp, deleted)` | `deleteRowsInterface` | `HEkk::deleteRows` |
| `onChangeCosts(lp, changed)` | `changeCostsInterface` | `updateStatus(kNewCosts)` |
| `onChangeColBounds(lp, basis, changed)` | `changeColBoundsInterface` | nonbasic moves of the changed nonbasic columns from their new bounds and the object's status, then `updateStatus(kNewBounds)` |
| `onChangeRowBounds(lp, basis, changed)` | `changeRowBoundsInterface` | the same for rows (a logical's move is the opposite of a column's) |
| `onChangeCoefficient(lp, row, col, value)` | `changeCoefficientInterface`; `value` as stored (0 when dropped as small) | `updateStatus(kNewRows)` |
| `onScaleCol(lp, col, scale)`, `onScaleRow(lp, row, scale)` | `scaleColInterface`, `scaleRowInterface` | a negative scale flips the nonbasic move; `updateStatus(kScaledCol / kScaledRow)` |
| `onNewBasis()` | `newHighsBasis` (basis set, read or invalidated) | `updateStatus(kNewBasis)` |

The object keeps only its own `HighsBasis` in step
(`setNonbasicStatusInterface`, `appendNonbasicColsToBasisInterface`,
`appendBasicRowsToBasisInterface`); the simplex basis (`nonbasicFlag_`,
`nonbasicMove_`, `basicIndex_`) is the built-in's, and it derives the
nonbasic moves from the object's statuses and the new bounds. That
derivation is the same function of bounds and status that the object's
loops used to apply, so the moves are unchanged. `clearSolver` calls
`clear()`, `invalidateEkk` calls `invalidate()`.

Edits without a hook today, because the built-in needs none:
`changeObjectiveSense` and `changeObjectiveOffset` (the built-in rebuilds
its costs from the LP, sense included, when the LP is moved in for the
next solve; the offset never enters the simplex), `changeColsIntegrality`
(no simplex reads integrality) and `passHessian` (QP data; it calls
`clearSolver`, which reaches the solver as `clear()`). A second
implementation with an incremental edit log needs hooks for the first
three before it can keep state across them: a sense flip negates its
costs and so its duals (the composite above the object drops its engine
state on a sense or offset change today). They are to be added with that
implementation, not before.

#### What an implementation with an edit log gets

The composite above the object (`BeersLpBackend`) keeps its edit log in
`DirtySet` (`beers/lp_iface/BeersLpEditLog.h`): per kind (columns, rows,
costs) the indices edited since the last solve, the values read from the
model at the next solve, an overflow past a quarter of `n + m`, and a
remap on row deletion. The hooks carry everything it records today:

| hook | composite call today | what the hook gives |
|---|---|---|
| `onChangeColBounds`, `onChangeRowBounds` | `changeColBounds[Range]` / `changeRowBounds[Range]`: `noteEdits(cols/rows, set)` or `noteEditRange(from, to)` on the node route and the cleanup lane | the index collection (set, interval or mask) and the new bounds in `lp` |
| `onChangeCosts` | `changeColCosts[Range]`: `noteCostEdits()` and the lane's cost kind | the index collection and the new costs in `lp` |
| `onChangeCoefficient` | `changeCoefficient`: carry the basis, mark it inexact when `col` is basic, reload | row, column, stored value; the object's basis says whether `col` is basic |
| `onAddRows` | `addRows`: append in place (`appendRows(num, lower, upper, nz, start, index, value)`) | the bounds as the tail of `lp`, the new rows row-wise in `new_rows` |
| `onAddCols` | `addCols`: carry the basis, new columns nonbasic at a bound | costs and bounds as the tail of `lp`, the new columns in `new_cols`, the object's statuses for them in `basis` |
| `onDeleteRows` | `deleteRows{Range,Mask}`: delete in place, `DirtySet::remap` | the deleted rows in the old index space and the old row count (`dimension_`) |
| `onDeleteCols` | `deleteCols{Range,Mask}`: carry the basis without the deleted columns | the deleted columns in the old index space |
| `onScaleCol`, `onScaleRow` | no composite call (not in its interface) | index and factor |
| `onNewBasis` | `setBasis`: mark the lanes cold, restore a kept state or abandon | the new basis is the object's `basis_` |
| `clear`, `invalidate` | `clearSolverState`: drop the engine state | - |

Solve kinds: `kIncumbent` (the object's LP, with or without a basis),
`kReduced` (the presolved LP), `kPostsolveCleanup` (the original LP after
postsolve, in `optimizeModel` and `callRunPostsolve`), `kIpmCleanup`
(after an unwelcome interior point status, in `solveLp`) and
`kPrimalSettle` (the primal solve that settles presolve's
unbounded-or-infeasible verdict). The built-in ignores the kind.

### Services: factor, rays, iterate, ranging, clocks, checks

| family | method | object caller | built-in |
|---|---|---|---|
| basis and factor | `formBasisAndFactor(solver_object, only_from_known_basis)`: for an alien (or invalid but useful) basis it only repairs the object's basis and returns ok without a factor; otherwise it installs and factors the basis | alien `setBasis` (repair), `getBasicVariablesInterface` without an invert (install and factor) | `formSimplexLpBasisAndFactor`, now defined in `HighsSimplex.cpp` (still declared in `HighsSolution.h`, where `solveLpSimplex` calls it) |
| | `hasInvert()` | `hasInvert`, the invert gates of the basis-inverse, basis-solve, reduced row / column and `getKappa` calls, `putIterate`, the rays, IIS | `status_.has_invert` |
| | `basicIndex()` | `getBasicVariablesArray`, `getBasicVariablesInterface`, the primal ray | `basis_.basicIndex_` |
| | `isNonbasic(var)` | the primal ray's debug check of its entering variable | `basis_.nonbasicFlag_` |
| factor solves | `basisSolve(lp, vector, transpose)` | `basisSolveInterface` (all dense basis solves, the ray computations) | NLA pointers for `lp`, then `btran` / `ftran` with expected density 1 |
| | `basisInverseRow(lp, row, value, row_ep)` | `getBasisInverseRowSparse` (value 1), `getDualRaySparse` (the ray's row and sign) | `btran` of `value * e_row` with the built-in's own row density estimate |
| | `basisCondition(lp, exact, report)` | `getKappa` | `computeBasisCondition` |
| rays | `dualRayRecord()`, `primalRayRecord()` (records by reference), `clearRayRecords()` | `getDualRaySparse`, `getDualRayInterface`, `getPrimalRayInterface`, IIS, `clearRayRecords` | `dual_ray_record_`, `primal_ray_record_` |
| iterate and warm data | `hasIterateToGet()`, `putIterate()`, `getIterate(lp, basis)` | `putIterate`, `getIterate` | `initialised_for_new_lp`, `putIterate`, `getIterate` + `getHighsBasis` |
| | `dualEdgeWeights()`, `primalPhase1Dual()`, `hotStart()` | `getDualEdgeWeights`, `getPrimalPhase1Dual`, `getHotStart` | as before |
| ranging | `ranging(solver_object, ranging)` | `getRangingInterface` | `getRangingData`, which now takes the built-in's `HEkk` as an argument |
| clocks and statistics | `cumulativeSyntheticTick()`, `cumulativeBuildSyntheticTick()`, `cumulativeScanWork()`, `stats()`, `reportStats(file)` | the `Highs` getters of the same names | HEkk's counters |
| consistency checks | `retainedDataOk(lp)`, `factorRowCompatible(num_row)` | `optimizeModel` (assert), `returnFromHighs` | `debugRetainedDataOk`; `lpFactorRowCompatible` when a factor is held (true otherwise) |

The basis solves keep their densities: the dense solves use 1 as before,
the unit-vector row solves the built-in's own estimate.

Still built-in-shaped, for the second implementation to honour or change:

- `solve`, `formBasisAndFactor` and `ranging` take the
  `HighsLpSolverObject`, which still carries the built-in's instance
  (`ekk_instance_`, read by `solveLpSimplex`); that field is to be removed
  when the second implementation arrives.
- The ray records are the built-in's `HighsRayRecord`, returned as mutable
  references that the object writes computed ray values into; around the
  cost change of the dual-ray re-solve the object saves and restores the
  primal ray record, because the built-in clears its ray records on new
  costs.
- `hasIterateToGet()` means "initialised for a new LP" (the built-in's
  gate for `getIterate`), not "an iterate was put".
- The pointers from `basicIndex()` and `dualEdgeWeights()` stay valid until
  the next solve, factor, edit or clear.
- `stats()` and `hotStart()` return the built-in's own structures
  (`HighsSimplexStats`, `HotStart`).

## Warm re-solve entry and lazy export

`Highs::resolve(const BeersSimplexRequest&)` is the object's warm
re-solve of its incumbent LP. It completes the request's limits, decides
whether the call may be answered without the skeleton, builds a
`BeersSimplexResolveState` (the object itself plus references to the
members a per-solve wrapper answers into) and calls
`BeersSimplexSolver::resolve(state, request)`: each implementation brings
its own per-solve wrapper. The name says what the caller asks for, a
re-solve of the LP as edited since the last solve from the object's
retained state, without naming a method or an entry of the built-in;
`run()` and `optimizeLp()` stay what they are.

The built-in (`HighsSimplex::resolve`) is exactly `state.highs.run()` or
`state.highs.optimizeLp()`, as `request.entry` says, so results, info, log
lines and clocks are those of that call. It never holds a part back, and
`mayAnswerDirectly()` is false, so the object does not evaluate the
direct-path predicate for it.

### The request

| field | meaning | completed by `Highs::resolve` with |
|---|---|---|
| `entry` | `BeersSimplexEntry::kRun` or `kOptimizeLp`: the entry the caller would call otherwise | - |
| `hints` | the caller's class and context bits (the upper interface's hint bits), opaque to the object; filled by the adapter, read by no implementation yet | - |
| `time_limit` | wall seconds left for this solve | what `time_limit` leaves of the object's run time |
| `iteration_limit` | simplex iterations for this solve | `simplex_iteration_limit` |
| `objective_cutoff` | in the model's sense | `objective_bound` (the smaller when minimising, the larger when maximising) |

The completed request is the single truth for an implementation's
limits: it reads its limits from it only, whether the caller set them in
the request or only as options. Other options (tolerances, strategy,
`objective_target`) it reads from `state.options`. The work stop and the
interrupt flag are not request fields: they act through the object's
simplex interrupt callback (the adapter's `armCallback`), which an
implementation polls (below). A preferred start is not a field either:
the adapter has no producer for one; it comes with the kept-state methods
of the engine implementation.

### When the skeleton may be skipped

The object decides, once per call, in
`Highs::directSimplexPathAdmissible(entry)`: the direct path is admissible
only when the skeleton would do nothing on this call but solve the
incumbent LP from its useful basis by simplex and check the answer. Every
condition excludes a skeleton duty:

| condition | duty it excludes |
|---|---|
| `output_flag` off | model statistics, solve reports, every skeleton log line |
| `kRun` only: no read or write file option, no user objective or bound scale, no multi-objective | file actions, user scaling, `multiobjectiveSolve` |
| `use_warm_start` on | the solver cleared first |
| `highs_debug_level` at its minimum | the debug-level assessment of the LP and the options |
| `solver` = `simplex` or `choose`, no centring, no iCrash | another method |
| no infinite costs | `handleInfCost` / `restoreInfCost` |
| not QP, not MIP (semi-variables included) | the QP, MIP and semi-variable routes |
| at least one column | the empty-model answer |
| valid and useful basis | presolve, or a basis built from a solution (`basisForSolution`) |
| column-wise matrix | `ensureColwise` |
| no crossed bounds (scan) | `infeasibleBoundsOk` (it fixes tiny crossings or answers infeasible) |
| no matrix value too large for the current option (scan) | the `hasLargeValue` error |

Not excluded, because the direct path does not need them: the model's
vectors are kept at their exact sizes by every load and edit
(`exactResizeModel`), and no task scheduler or profiling is set up (an
implementation that needs either takes the skeleton). When the predicate
is false the implementation must go through the skeleton. The two scans
are O(n + m + nnz) per call; they are evaluated only for an implementation
that may answer directly, and caching them across edits is the engine
implementation's measurement to make.

### Who sets what on a direct answer

| field | who |
|---|---|
| `model_status` | the wrapper |
| `info`: invalidated, then `valid`, objective, this solve's simplex count (others 0), primal and dual solution status, `basis_validity` | the wrapper |
| `info`: every KKT measure (`getKktFailures`): primal and dual infeasibility counts, maxima and sums; relative primal and dual infeasibility counts and maxima; primal and dual residual error counts and maxima, absolute and relative; complementarity violation count and maximum; `primal_dual_objective_error` | the wrapper |
| `info`: semi-variable measures and MIP fields | left as `info.invalidate()` sets them (the direct path never sees semi-variables or integers) |
| solution and basis validity flags; basis `debug_origin_name` (non-empty: `setBasis` and the built-in assert it when the basis comes back), `debug_id` and `debug_update_count` (free: read only by dev logs, prints and the built-in's own debug report, never compared across implementations) | the wrapper, eagerly |
| the vectors | the wrapper: written at the LP's dimensions, or reported in `pending_parts` (written last); no basis status `kNonbasic` (the skeleton refines those before it solves) |
| run clock (`getRunTime`) | the wrapper: advanced by its wall time |
| limits | the wrapper: those of the completed request |
| callbacks and work | the wrapper polls the object's callback at `kCallbackSimplexInterrupt` once per simplex iteration (as the built-in's `bailout`, with `data_out.simplex_iteration_count`), with `cumulativeSyntheticTick`, `cumulativeBuildSyntheticTick` and `cumulativeScanWork` current at each poll; the caller's work stop and interrupt flag act there |
| run data (invalidated; valid after `kRun`), `called_return_from_optimize_model`, `returnFromHighs` (sizes, consistency and retained-data checks, run clock stopped) | the object, after the call |
| options, model, edits and their invalidations, ranging, IIS, presolve data, the materialisation rules | the object, for every implementation |

### Held-back parts and when they are exported

`BeersSimplexPart`: primal (`col_value`, `row_value`), dual (`col_dual`,
`row_dual`), basis (`col_status`, `row_status`): vectors only. Only a
direct answer may leave parts pending; every answer of `run()` /
`optimizeLp()` and of every solve inside them is written. The object keeps
the pending bits (`Highs::simplex_pending_`) and, before any of its code
reads a pending part or rewrites it in place, calls
`exportParts(parts, solution, basis)`: the implementation writes exactly
those vectors, at the dimensions of the LP the answer was solved on, with
the values an export right after the solve would have written. The test is
inline (`materialiseSimplexAnswer`), so under the built-in each hook is a
test of a bit that is never set (the built-in counts `exportParts` calls,
and the unit test requires the count to stay 0).

- **Keeping and dropping.** The implementation keeps every part it
  reported, unchanged and exportable, until its next `resolve` or
  `clear()`: no edit hook, `onNewBasis` or `invalidate()` releases it. The
  object does not notify it of a drop; at the next `resolve`,
  `state.pending_parts` shows which reported parts are still pending (a
  cleared bit was exported or dropped). The object exports everything
  pending before calling `clear()`.
- **Re-entrancy.** `exportParts` may be called while the implementation's
  own `resolve` runs (a fallback into the skeleton exports everything at
  its entry; a user callback may call a getter), so the previous answer
  stays exportable until the wrapper writes `pending_parts` for the new
  one, which it does last.
- **Threads.** The object is not thread-safe; with parts pending its const
  getters write through mutable state, so no two threads may read an
  object's solution or basis at the same time while anything is pending.
- **Reference validity.** `getSolution()` and `getBasis()` return
  references to the object's members, valid for its life; their content is
  the current answer only as of the getter call. A holder that keeps the
  reference across a later solve and reads it without calling the getter
  again may see an older answer while parts are pending (under the
  built-in it sees the new one), so it calls the getter again after each
  solve.

Two decisions keep every existing getter's HiGHS semantics:

- **(a) A model edit keeps what HiGHS keeps.** HiGHS lowers the validity
  flags on an edit but keeps the vectors: after a bound change
  `getSolution()` still returns the last answer's values with
  `value_valid = false`. So a part stays pending across an edit that only
  invalidates it (costs, objective sense and offset, integrality, and the
  solution across bound and coefficient edits), and the implementation
  still owes it. The object exports first where the edit reads or rewrites
  the part in place: the basis before bound, coefficient and scaling edits
  (changed nonbasic statuses are rewritten, a basic column is tested, the
  bound hooks receive the basis), the primal values when a bound edit
  without a useful basis tests them for feasibility. Before an edit that
  changes the LP's dimensions (adding or deleting columns or rows) it
  exports every pending part, so a pending part always has the LP's
  dimensions and `forceHighsSolutionBasisSize` can leave it alone;
  `clearModel` / `passModel` drop pending parts, since the vectors are
  resized to the new model anyway. Dropping a pending part on an edit
  instead would make the getters return an older answer than HiGHS
  does.
- **(b) A basis or solution set from outside.** `setBasis` replaces the
  basis as a whole, so it drops a pending basis (the alien basis of an LP
  without rows is written in place: exported first); it keeps pending
  solution parts, because HiGHS keeps the solution across `setBasis`: the
  implementation still owes them after `onNewBasis`, whatever start it
  takes from the new basis. `getIterate` drops a pending basis once it has
  replaced it. `readBasis` exports the basis first (it starts from the
  current one). `setSolution` merges (a primal-only solution keeps the old
  duals), so it exports everything first, as do `readSolution`,
  `crossover` and `postsolve`.

The cost of (a) for a lazy implementation: the basis is exported before
every bound edit that follows a solve (a node's branching edit). Keeping it
pending would need the implementation to apply the object's nonbasic status
rule for changed bounds itself, bit for bit; that is left to the engine
implementation to measure and, if it pays, to propose as a separate
contract change.

### Reader list (`Highs` members that touch `solution_` or `basis_`)

54 functions: 52 out of line (`Highs.cpp`, `HighsInterface.cpp`,
`HighsDeprecated.cpp`) and the inline getters `getSolution` and `getBasis`.

| class | functions | hook |
|---|---|---|
| getters and exports (11) | `getSolution`, `getBasis`, `getFixedLp`, `getDualObjectiveValue`, `assessPrimalSolution`, `writeSolution` (both), `writeBasis`, `getBasicVariablesInterface`, `getRangingInterface`, `getIllConditioning` | export the parts read |
| in-place edits (10) | `addColsInterface`, `addRowsInterface`, `deleteColsInterface`, `deleteRowsInterface` (all parts), `changeColBoundsInterface`, `changeRowBoundsInterface`, `changeCoefficientInterface`, `scaleColInterface`, `scaleRowInterface` (basis), plus `feasibleWrtBounds` (primal) | export first |
| set / replace (7) | `setSolution`, `readSolution`, `crossover`, `getIisInterface` (export all), `readBasis` (export the basis), `setBasis`, `getIterate` (drop the basis) | as listed |
| skeleton entry (1) | `calledOptimizeModel` (also `run`, `presolve`, `postsolve`, `feasibilityRelaxation`, which touch the parts only through it) | export all |
| return checks (2) | `forceHighsSolutionBasisSize` (leaves pending parts alone), `returnFromHighs` (exports the basis before its debug consistency check; everything before `clear()`) | as listed |
| inside an entry (15) | `runPresolve`, `completeSolutionFromDiscreteAssignment`, `basisForSolution`, `callSolveLp`, `callSolveQp`, `callSolveMip`, `callRunPostsolve`, `returnFromOptimizeModel`, `reportSolvedLpQpStats`, `callLpKktCheck`, `restoreInfCost`, `userScaleSolution`, `elasticityFilterReturn`, `returnFromLexicographicOptimization`, `multiobjectiveSolve` | none: their entry exported everything |
| through a hooked caller (6) | `setNonbasicStatusInterface` (bound edits), `appendNonbasicColsToBasisInterface`, `appendBasicRowsToBasisInterface` (adds), `formIllConditioningLp0`, `formIllConditioningLp1` (`getIllConditioning`), `releaseMemory` (`clearModel` drops first) | none |
| flags only (2) | `invalidateSolution`, `invalidateBasis` | none |

`clearModel` (drop) and `clearSolver` (export before `clear()`) carry a
hook as well without touching the vectors themselves. The 15 functions
that touch only `info_` need none.

### Callers

`HighsLpBackend` builds the request from its `LpSolveRequest` (entry from
its configuration, hints, time left after its set-up, iteration limit,
cutoff) and calls `resolve` wherever it solves an LP by simplex: an
explicit dual or primal simplex method, or the default method with
`solver` = `simplex` or `choose`, without centring or iCrash (which
overrides any method); interior point, first-order and iCrash solves keep
`run()` / `optimizeLp()`. The raw hand-out's native re-solve does the same.
The composite above it (`BeersLpBackend`) is unchanged and keeps answering
hinted solves itself, so under `beers-lp` no hinted solve reaches the new
entry yet; under `highs` every simplex solve of the adapter does.

A way to install another implementation does not exist (the object
builds its simplex solver in its constructor), so the lazy contract has no
fake implementation under test yet; the conformance test belongs with the
mechanism that selects an implementation. `Highs::simplexSolver()` gives
const access for inspection: the unit test reads the built-in's call
counts, the completed request and the direct-path decision through it.

## Ownership and lifetime

- The object owns the model, `basis_`, `solution_`, `info_`,
  `model_status_`, options, callback, timer, the presolve flow and the
  postsolve stack. The implementation owns what a simplex keeps between
  solves (for the built-in: the `HEkk` instance's factor, simplex basis,
  edge weights, ray records, saved iterate, tick counters and statistics).
- `Highs::simplex_` is a `std::unique_ptr<BeersSimplexSolver>`, created in
  the constructor. The built-in holds a reference to the object's
  `ekk_instance_` member, which stays where it was; `simplex_` is declared
  after it.
- Because the implementation refers to members of its object, `Highs` is
  neither copyable nor movable (copy and move are deleted). The tree
  contained no copy or move of a `Highs` object, so nothing had to change.
  Clones of an LP stay recipes (options, model and basis passed to a
  fresh object), as `HighsLpBackend::clone` does.
- `HighsLpSolverObject` carries `simplex_` (the object's solver) next to
  `ekk_instance_`, and `simplex_solve_kind_`, which `Highs::callSolveLp`
  sets from its `kind` argument (default `kIncumbent`).

## What goes through the interface so far

| group | sites |
|---|---|
| solve entry | `solveLp` (`HighsSolve.cpp`): the simplex path and the interior point clean-up |
| retained-data lifecycle around the presolved LP | `Highs::optimizeModel`: the LP names, `clear` before the presolved LP and when no postsolve follows, the pivot threshold handed to the clean-up solve, `invalidate` before the clean-up solve and when the caller finishes an interior point solve; `Highs::callRunPostsolve`: `invalidate` and the LP name |
| solver object | the four `HighsLpSolverObject` constructions (`callSolveLp`, alien `setBasis`, `getBasicVariablesInterface`, `getRangingInterface`) |
| model edits and the simplex basis | every edit in `HighsInterface.cpp` (adds, deletes, costs, bounds, coefficient, scaling), `clearSolver`, `invalidateEkk`, `newHighsBasis` |
| factor, rays, iterate, ranging, clocks, checks | every remaining use, see the services table |

Outside `highs/simplex/`, `ekk_instance_` is now named only where the
built-in needs it: the member of `Highs`, the built-in's construction and
the built-in itself (`HighsSimplex.{h,cpp}`), and the
`HighsLpSolverObject` field with the object's four constructions of the
solver object, because `solveLpSimplex` (`highs/simplex/HApp.h`) and
`formSimplexLpBasisAndFactor` read the instance from it. The ctest
`beers_simplex_interface_access` (`beers/check/check_simplex_access.py`)
fails on any other use. The field can go once the built-in owns its
`HEkk`.

## Behaviour

The change is a forwarding layer: trees, iteration counts, tick clocks and
log lines are unchanged under `bilevel_simplex_solver=highs` and
`beers-lp`. The only new cost is one virtual call per forwarded site, the
request built per simplex solve of the adapter, and an inline test of a
never-set bit at each materialisation hook.
