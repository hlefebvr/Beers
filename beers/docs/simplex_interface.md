# Simplex interface inside the `Highs` object

A `Highs` object reaches its simplex solver through one abstract class,
`BeersSimplexSolver` (`beers/forked/lp_data/BeersSimplexSolver.h`), the solve
interface, and through the retained-state interface
`BeersSimplexRetainedState` in the same header when the solver keeps
retained states (`BeersSimplexSolver::retained()`, [Without retained
states](#without-retained-states)). The solve interface has two
implementations: the built-in HiGHS simplex (`HighsSimplex`) and the Beers
LP engine (`BeersSimplex`, `beers/lp_iface/BeersSimplex.{h,cpp}`). The
object builds the one its `bilevel_simplex_solver` option selects
([Selection](#selection)), so with `beers-lp` every simplex solve of every
solver object goes to the engine, and with `highs` every one goes to the
built-in. The engine implementation also holds the engine's routes
(`BeersLpRoutes`, [Routes at the seam](#routes-at-the-seam)): an LP whose
solver object has a route class set answers the hinted LP classes of
[beers_lp.md](beers_lp.md) inside `Highs::resolve`. Every LP of the MIP and
bilevel layers is a solver object of its own, solved through the per-solve
recipe `BeersObjectLp` ([LPs on their solver objects](#lps-on-their-solver-objects));
there is no LP interface above the object any more.

## Classes

| class | file | role |
|---|---|---|
| `BeersSimplexSolver` | `beers/forked/lp_data/BeersSimplexSolver.h` | abstract solve interface, non-copyable, which every implementation answers: what it keeps between solves and the calls on it (`clear`, `invalidate`, the model edit hooks, basis and factor, the saved iterate and the dual edge weights, the retained-data checks), the solves, the answer and its lazy export, `bind`, `setLpName`, the pivot threshold, the ray records, work clocks and statistics, and `retained()`; the object holds its simplex solver as this class |
| `BeersSimplexRetainedState` | same | abstract retained-state interface, non-copyable, without default answers: the retained states (basis tags and offers, kept starts, the saved-iterate slot, shared LP data, their memory), the own basis form, the services answered from a retained state (dense rows of `B^-1`, reduced rows and columns) and the own paths for hinted requests (`setClass`, hints, the answer note and vectors, the deferred dual export). `BeersSimplex` implements it and returns itself from `retained()`; the built-in does not, and returns `nullptr` |
| `BeersSimplexSolveKind` | same | what a solve is for, as the object knows it at the call site |
| `HighsSimplex` | `beers/forked/lp_data/HighsSimplex.{h,cpp}` | the built-in simplex (`HEkk`, `solveLpSimplex`) behind the interface |
| `BeersSimplex` | `beers/lp_iface/BeersSimplex.{h,cpp}` | the Beers LP engine (`beers/lp`) behind the interface: the translating adapter between the object's types and the engine's neutral ones |
| conversions | `beers/lp_iface/BeersHighsConversions.{h,cpp}` | the model, basis, basis-status and sense conversions between the object's types and the neutral ones of `beers/lp/LpTypes.h`, used by `BeersSimplex`, `BeersObjectLp`, the request dump and the replay tool `beers/check/BeersLpReplay.cpp` (its model conversion from the object's LP is its own); its header states the basis-status value correspondence as `static_assert`s |
| `BeersSimplexFactory` | `beers/forked/lp_data/BeersSimplexSolver.{h,cpp}` | the registration hook through which the object builds a `BeersSimplex` without naming an engine header |

The interface and its types carry the Beers name, while
the files sit in `beers/forked/lp_data/` because they speak the object's types
and `Highs.h` includes the interface. The built-in HiGHS simplex
behind it is `HighsSimplex`; the engine's implementation is `BeersSimplex`.

`third_party/highs/highs/simplex/` itself is unchanged: the built-in implementation calls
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

Edits without a hook, because neither implementation needs one:
`changeObjectiveSense` and `changeObjectiveOffset` (the built-in rebuilds
its costs from the LP, sense included, when the LP is moved in for the
next solve; the engine implementation compares the LP's sense and offset
with those of its load at every solve and reloads on a change, O(1), since
a sense flip negates its costs and duals), `changeColsIntegrality` (no
simplex reads integrality: an LP solve ignores it) and `passHessian` (a
quadratic objective, which `run()` refuses; it calls `clearSolver`, which reaches the solver as `clear()`).

The object also rewrites its LP in place outside the edit functions. Each
such writer calls `onLpRewritten()` (an implementation with a copy of the
LP reloads it; the built-in, which reads the LP at every solve, ignores it):

| writer | what it rewrites |
|---|---|
| `userScaleModel` (user objective / bound scaling and unscaling around `run`) | matrix values, costs, bounds |
| `handleInfCost`, `restoreInfCost` | costs and bounds of infinite-cost columns |
| `assessSemiVariables` (its three call sites), `unapplyMods` | semi-variable bounds and types |
| `completeSolutionFromDiscreteAssignment` (fix and restore) | bounds and types of the fixed columns |
| `getDualRayInterface` (costs restored after the zero-cost re-solve) | costs |
| `changeObjectiveSense`, `changeObjectiveOffset` | sense, offset |

The repair of bounds crossed within the tolerance (`infeasibleBoundsOk`)
is a bound edit, not a rewrite: it calls `onBoundsRepaired(lp, basis,
cols, rows)` with the repaired entries, whose default is `onLpRewritten()`
(the built-in does nothing); the engine implementation treats it as bound
edits of those entries, so the routes keep their states.

Not writers of the incumbent LP: `passModel` / `clearModel` (they reach the
solver through `clear()`), presolve and postsolve (the presolved LP is a
separate object; postsolve writes the solution and basis), `getFixedLp`
(a copy). The edit
functions themselves reach their hooks. The engine implementation also
compares every bound and cost with its state on skeleton solves, as a net
for a writer missed in this table (the matrix it cannot compare).

#### What an implementation with an edit log gets

The engine's routes keep their edit log in `DirtySet`
(`beers/lp_iface/BeersLpEditLog.h`): per kind (columns, rows, costs) the
indices edited since the last solve, the values read from the model at the
next solve, an overflow past a quarter of `n + m`, and a remap on row
deletion. The engine implementation feeds it from the hooks (until the
routes moved behind the object, the composite LP backend above it fed it
from its own edit calls, named in the middle column). A set of entries
reaches the cost and bound hooks in the caller's order (`order`), so the
log lists them as the caller wrote them:

| hook | the routes' call | what the hook gives |
|---|---|---|
| `onChangeColBounds`, `onChangeRowBounds` | `changeColBounds[Range]` / `changeRowBounds[Range]`: `noteEdits(cols/rows, set)` or `noteEditRange(from, to)` on the node route and the cleanup lane | the index collection (set, interval or mask) and the new bounds in `lp` |
| `onChangeCosts` | `changeColCosts[Range]`: `noteCostEdits()` and the lane's cost kind | the index collection and the new costs in `lp` |
| `onChangeCoefficient` | `changeCoefficient`: carry the basis, mark it inexact when `col` is basic, reload | row, column, stored value; the object's basis says whether `col` is basic |
| `onAddRows` | `addRows`: append in place (`appendRows(num, lower, upper, nz, start, index, value)`) | the bounds as the tail of `lp`, the new rows row-wise in `new_rows` |
| `onAddCols` | `addCols`: carry the basis, new columns nonbasic at a bound | costs and bounds as the tail of `lp`, the new columns in `new_cols`, the object's statuses for them in `basis` |
| `onDeleteRows` | `deleteRows{Range,Mask}`: delete in place, `DirtySet::remap` | the deleted rows in the old index space and the old row count (`dimension_`) |
| `onDeleteCols` | `deleteCols{Range,Mask}`: carry the basis without the deleted columns | the deleted columns in the old index space |
| `onScaleCol`, `onScaleRow` | none (not in the LP interface) | index and factor |
| `onNewBasis` | `setBasis`: mark the lanes cold, restore a kept state or abandon | the new basis is the object's `basis_` |
| `clear`, `invalidate` | `clearSolverState`: drop the engine state | - |

Solve kinds: `kIncumbent` (the object's LP, with or without a basis),
`kReduced` (the presolved LP), `kPostsolveCleanup` (the original LP after
postsolve, in `optimizeModel` and `callRunPostsolve`), `kIpmCleanup`
(after an unwelcome interior point status, in `solveLp`) and
`kPrimalSettle` (the primal solve that settles presolve's
unbounded-or-infeasible verdict). The built-in ignores the kind.

### Services: factor, rays, iterate, clocks, checks

| family | method | object caller | built-in |
|---|---|---|---|
| basis and factor | `formBasisAndFactor(solver_object, only_from_known_basis)`: for an alien (or invalid but useful) basis it only repairs the object's basis and returns ok without a factor; otherwise it installs and factors the basis | alien `setBasis` (repair), `getBasicVariablesInterface` without an invert (install and factor) | `formSimplexLpBasisAndFactor`, now defined in `HighsSimplex.cpp` (still declared in `HighsSolution.h`, where `solveLpSimplex` calls it) |
| | `hasInvert()` | `hasInvert`, the invert gates of the basis-inverse, basis-solve, reduced row / column and `getKappa` calls, `putIterate`, the rays | `status_.has_invert` |
| | `basicIndex()` | `getBasicVariablesArray`, `getBasicVariablesInterface`, the primal ray | `basis_.basicIndex_` |
| | `isNonbasic(var)` | the primal ray's debug check of its entering variable | `basis_.nonbasicFlag_` |
| factor solves | `basisSolve(lp, vector, transpose)` | `basisSolveInterface` (all dense basis solves, the ray computations) | NLA pointers for `lp`, then `btran` / `ftran` with expected density 1 |
| | `basisInverseRow(lp, row, value, row_ep)` | `getBasisInverseRowSparse` (value 1), `getDualRaySparse` (the ray's row and sign) | `btran` of `value * e_row` with the built-in's own row density estimate |
| | `basisCondition(lp, exact, report)` | `getKappa` | `computeBasisCondition` |
| rays | `dualRayRecord()`, `primalRayRecord()` (records by reference), `clearRayRecords()` | `getDualRaySparse`, `getDualRayInterface`, `getPrimalRayInterface`, `clearRayRecords` | `dual_ray_record_`, `primal_ray_record_` |
| iterate and warm data | `hasIterateToGet()`, `putIterate()`, `getIterate(lp, basis)` | `putIterate`, `getIterate` | `initialised_for_new_lp`, `putIterate`, `getIterate` + `getHighsBasis` |
| | `dualEdgeWeights()` | `getDualEdgeWeights` | as before |
| clocks and statistics | `cumulativeSyntheticTick()`, `cumulativeBuildSyntheticTick()`, `cumulativeScanWork()`, `stats()`, `reportStats(file)` | the `Highs` getters of the same names | HEkk's counters |
| consistency checks | `retainedDataOk(lp)`, `factorRowCompatible(num_row)` | `optimizeModel` (assert), `returnFromHighs` | `debugRetainedDataOk`; `lpFactorRowCompatible` when a factor is held (true otherwise) |

The basis solves keep their densities: the dense solves use 1 as before,
the unit-vector row solves the built-in's own estimate.

Still built-in-shaped, for the second implementation to honour or change:

- `solve` and `formBasisAndFactor` take the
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
- `stats()` returns the built-in's own structure (`HighsSimplexStats`).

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
| `hints` | the caller's class and context bits (the upper interface's hint bits), opaque to the object; the engine implementation's routes choose by them | - |
| `start`, `presolve`, `method` | the caller's start (`kWarm`, or `kCold`: basis and solver state discarded first), explicit presolve choice and simplex method; under the built-in they act through the options the caller set | - |
| `time_limit` | wall seconds left for this solve | what `time_limit` leaves of the object's run time |
| `iteration_limit` | simplex iterations for this solve | `simplex_iteration_limit` |
| `objective_cutoff` | in the model's sense | `objective_bound` (the smaller when minimising, the larger when maximising) |
| `work_stop`, `work_clock`, `work_clock_data` | a stop on the caller's work clock, read through `work_clock` (the object's work counters included) | - |
| `interrupt` | a flag another thread raises | - |
| `callback_required` | the caller's callback must see every iteration: an own path that does not poll it leaves the request to the skeleton | - |
| `set_up`, `set_up_data` | the caller's set-up of the options and the callback for a solve that reads them (below) | - |

The completed request is the single truth for an implementation's
limits: it reads its limits from it only, whether the caller set them in
the request or only as options. Other options (tolerances, strategy,
`objective_target`) it reads from `state.options`. On the skeleton and
the direct path the work stop and the interrupt flag act through the
object's simplex interrupt callback (the object LP's `armCallback`), which
an implementation polls (below); the routes read them from the request.

`set_up` lets a caller leave the options alone for a solve that does not
read them. The object LP passes it for every routed simplex request
instead of writing the request's limits, method and presolve choice into
the options and arming its callback (two option-name scans per field and
solve, restored after); a routed request with an interior point
method or a crossover choice, which the object's request
cannot carry, is set up before the call, so the routes read its method
from the options and leave it. Every routed request carries its work
stop and its clock; the set-up takes the wall spent since the call began
off the time limit, so a solve the routes leave runs with the time they
left (the direct path's limit likewise). `Highs::resolve` calls the
set-up (begin, then end on every exit)
before an implementation that does not take the request's hints, and the
engine implementation calls it only around a solve by the skeleton or the
direct path, never for an answer of its routes. A failed set-up is a
`kError` solve with no side effect.

### When the skeleton may be skipped

The object decides, once per call, in
`Highs::directSimplexPathAdmissible(entry)`: the direct path is admissible
only when the skeleton would do nothing on this call but solve the
incumbent LP from its useful basis by simplex and check the answer. Every
condition excludes a skeleton duty:

| condition | duty it excludes |
|---|---|
| `output_flag` off | model statistics, solve reports, every skeleton log line |
| `kRun` only: no read or write file option, no user objective or bound scale | file actions, user scaling |
| `kRun` only: `threads` 0 or the size of the scheduler the calling thread is attached to (or none attached) | the thread-count error of `initializeMultiThreading` |
| `use_warm_start` on | the solver cleared first |
| `highs_debug_level` at its minimum | the debug-level assessment of the LP and the options |
| `solver` = `simplex` or `choose`, no centring | another method |
| no infinite costs | `handleInfCost` / `restoreInfCost` |
| not QP, not MIP (semi-variables included) | the QP refusal, the MIP and semi-variable routes |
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
are evaluated only for an implementation that may answer directly; the
object keeps both across solves (the crossed count updated by each bound
edit, the large-value result dropped by a matrix edit or a change of
`large_matrix_value`), so a call costs O(1) after the first.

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
| run data (invalidated; valid after `kRun`), `called_return_from_optimize_model`, `returnFromHighs` (sizes, consistency and retained-data checks, run clock stopped) | the object, after the call; after an answer by the implementation's retained states (answer note `kOwn` or `kUnanswered`) `returnFromHighs` without its debug basis check and its retained-data check (such an answer leaves the basis statuses pending and the incumbent LP untouched): the sizes, the run clock, the LP's dimensions and the factor's row count (a clear when it differs) |
| options, model, edits and their invalidations, presolve data, the materialisation rules | the object, for every implementation |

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
  replaced it. `setSolution` merges (a primal-only solution keeps the old
  duals), so it exports everything first, as do `readSolution` and
  `postsolve`.

The cost of (a) for a lazy implementation: the basis is exported before
every bound edit that follows a solve (a node's branching edit). Keeping it
pending would need the implementation to apply the object's nonbasic status
rule for changed bounds itself, bit for bit; that is left to the engine
implementation to measure and, if it pays, to propose as a separate
contract change.

### Reader list (`Highs` members that touch `solution_` or `basis_`)

42 functions: 40 out of line (`Highs.cpp`, `HighsInterface.cpp`) and the inline getters `getSolution` and `getBasis`.

| class | functions | hook |
|---|---|---|
| getters and exports (7) | `getSolution`, `getBasis`, `getFixedLp`, `getDualObjectiveValue`, `assessPrimalSolution`, `writeSolution`, `getBasicVariablesInterface` | export the parts read |
| in-place edits (10) | `addColsInterface`, `addRowsInterface`, `deleteColsInterface`, `deleteRowsInterface` (all parts), `changeColBoundsInterface`, `changeRowBoundsInterface`, `changeCoefficientInterface`, `scaleColInterface`, `scaleRowInterface` (basis), plus `feasibleWrtBounds` (primal) | export first |
| set / replace (4) | `setSolution`, `readSolution` (export all), `setBasis`, `getIterate` (drop the basis) | as listed |
| skeleton entry (1) | `calledOptimizeModel` (also `run`, `presolve`, `postsolve`, which touch the parts only through it) | export all |
| return checks (2) | `forceHighsSolutionBasisSize` (leaves pending parts alone), `returnFromHighs` (exports the basis before its debug consistency check; everything before `clear()`) | as listed |
| inside an entry (12) | `runPresolve`, `completeSolutionFromDiscreteAssignment`, `basisForSolution`, `callSolveLp`, `callSolveQp`, `callSolveMip`, `callRunPostsolve`, `returnFromOptimizeModel`, `reportSolvedLpQpStats`, `callLpKktCheck`, `restoreInfCost`, `userScaleSolution` | none: their entry exported everything |
| through a hooked caller (4) | `setNonbasicStatusInterface` (bound edits), `appendNonbasicColsToBasisInterface`, `appendBasicRowsToBasisInterface` (adds), `releaseMemory` (`clearModel` drops first) | none |
| flags only (2) | `invalidateSolution`, `invalidateBasis` | none |

`clearModel` (drop) and `clearSolver` (export before `clear()`) carry a
hook as well without touching the vectors themselves. The 15 functions
that touch only `info_` need none.

### Callers

Every LP of the MIP and bilevel layers holds its `Highs` object (the MIP's
LP relaxation as a member, as upstream does; every other LP through an
owning `BeersObjectLp`) and solves it through `BeersObjectLp`
(`beers/lp_iface/BeersObjectLp.{h,cpp}`,
[LPs on their solver objects](#lps-on-their-solver-objects)). The object
LP builds the request from its `LpSolveRequest` (entry, hints, start,
method, time left after its set-up, iteration limit, cutoff, interrupt
flag and, on an LP with routes, its work stop and its clock) and calls
`resolve` wherever it solves an LP by simplex: an explicit dual or primal
simplex method, or the default method with `solver` = `simplex` or
`choose`, without centring (which overrides any method);
interior point solves keep `run()` /
`optimizeLp()`. On an LP whose solver object takes hinted requests (a
route class set, [Routes at the seam](#routes-at-the-seam)) every request
goes to `resolve`, whatever its method, so the routes see it first; under
`beers-lp` the object's simplex solver is `BeersSimplex`, which answers by
its routes, directly when the object admits it, or through the skeleton.
Edits, views, basis status reads, tableau and ray queries are the
object's own calls.

`Highs::simplexSolver()` gives const access for inspection: the unit tests
read the built-in's call counts, the completed request and the direct-path
decision, and `BeersSimplex::counts()`, through it.

## Routes at the seam

The engine's routes (`BeersLpRoutes`, `beers/lp_iface/BeersLpRoutes.{h,cpp}`:
the node route with its kept states and start store, the edit log, the
cleanup and face lanes, the cold and heuristic classes, the recovery
chain, the tolerance claims and the unanswered contract of
[beers_lp.md](beers_lp.md)) live inside the engine implementation, one
instance per solver object. They exist only on an object whose class asks
for them:

| type | meaning |
|---|---|
| `BeersSimplexClass` | the object's class: `lanes` (`kBeersSimplexLaneStates` = the node route's states, `kBeersSimplexLaneCleanup` = the cleanup lane), `class_id` (an opaque id; the object LP puts the tally class of an auxiliary LP there, `setAuxiliaryRoutes`), `nesting_level` (the sub-MIP level of the owner, for reports). `Highs::setSimplexClass` hands it to the retained-state interface (`setClass`); the built-in has none, so under `highs` no class builds anything |
| `BeersSimplexObject` | what `bind` gives the implementation once: the object, its LP and options (read only), model status, solution, basis, the held-back parts and the presolve work counter, so the routes' host reads and writes the object between solves (edits, basis reads, services); the built-in keeps none of them |
| `BeersSimplexAnswerNote` | how the last solve was answered: `kGeneric` (skeleton or direct path), `kOwn` (the routes answered; `work_stop` when a work stop ended it, `max_step_work`) or `kUnanswered` (no status, no solution until the next solve) |
| `BeersSimplexStartTag` | the tag a kept engine state is known by (`kind`, `tags[2]`) and a pointer to the caller's holder, moved in and out around the call (never copied: the start store reads the holder's count as the state's liveness) |

The routes reach the object through `BeersLpRouteHost`, which the engine
implementation provides: model views, solve defaults and the resolved
method, the object's basis as the routes' store (`store_`, kept apart
while the routes hold the basis), the LP presolve and postsolve of the
cold route as a service without a solve (its work booked into the
object's presolve work counter), the clear of the object's solver state
and the caller's effort clock. On `Highs::resolve` the engine
implementation hands every request to the routes first; what they do not
take (`kNotTaken`) goes to the direct path or the skeleton (with the
caller's set-up, above), and the routes follow its answer. Edits reach
the routes from the hooks as before and after pairs with the dimensions
passed explicitly; a basis the routes hand over during a structural edit
hook, still of the old dimensions, takes the edit's basis rule first.

The routes leave a request to the object exactly where the composite LP
backend left it to its solver object's own solve (`Host::nativeSolveRequired`): the
caller's callback must see every iteration, or the LP has a crossed bound.
Whether the object may skip its skeleton for a request the routes leave is
the separate, strict predicate above. A routed answer does without these
skeleton duties, none of them part of its contract: log lines (output on),
the clear of a solve without warm start (the routes choose their starts),
the debug-level assessment and run()'s thread-count check. An LP with an
infinite cost is refused by the engine's load and solved by the skeleton
(`handleInfCost`).

The object's run clock (`getRunTime`) runs while the routes work only on
a request whose options were set up before the call
(`BeersSimplexResolveState::set_up_before_call`): by the caller (no
`set_up` in the request: an interior point method, a
crossover choice, an interior point iteration limit), or by the object,
which makes the request's set-up itself before the call when the
implementation does not take the request's hints. Its `time_limit` option
is the run time at that set-up plus the time left, so a solve the routes
leave sees their wall on that clock. A request with a deferred set-up takes the routes'
wall off the time left in the set-up call itself, and an answer of the
routes then reads no clock.
All three set-ups are tested (`BeersObjectLp-routes-wall-on-time-limit`):
the test hook `BeersLpRoutes::beforeRoutesForTesting` (per routes
object, reached through the test's LP; no option sets it) makes the
routes spend more than the request's time limit before they leave a cold
request, which then ends at the time limit instead of optimal.

For a request whose hints the implementation takes, `Highs::resolve`
makes no path decision (`direct_path_admissible` and
`own_path_admissible` read false): the routes answer it, and where they
leave it the engine implementation asks `directSimplexPathAdmissible`
itself before its direct path.

A drop of the routes' states the object announces (an in-place rewrite,
an option or external change, scaling) first exports the routes' vectors
of the last answer into the object, so a reader sees the answer and its
validity as under the built-in; a drop it did not announce lowers the
validity flags and the model status. The object's simplex work counters
stay continuous across a rebuild of the simplex solver.

### Object methods

| method | caller |
|---|---|
| `setSimplexClass` / `simplexClass` / `simplexTakesHints(hints)` | the object LP's route set-up (`takeEngineRoutes`, `enableCleanupLane`, `setAuxiliaryRoutes`, `setReportLevel`) and its routing query (`routesHints`) |
| `simplexAnswerNote` | the object LP's status mapping (route, work limit, unanswered) and `solveState` |
| `getSolutionVector(which)` / `mutableSolutionVector(which)` | the object LP's answer views (`colValues` ...): a view of the routes' or the held answer, no export, no copy |
| `primalValuesValid`, `dualValuesValid`, `basisValid` | flag reads that export nothing |
| `simplexAnswerObjective` | the object LP's `objectiveValue` while the routes hold the answer |
| `getBasisTag` / `setBasis(basis, tag)` | the object LP's `getBasis` / `setBasis`: the basis payload a later `setBasis` hands back; the routes restore a kept state by its tag before the object checks and installs the basis |
| `keepSimplexStart`, `releaseSimplexStart`, `preferSimplexStart` | the object LP's `keepStart`, `releaseStart`, `preferStart` (the tree search's queued nodes) |
| `simplexRetainedBytes` | the relaxation's `retainedBytes` (the tree-memory limit; read from other threads) |
| `putRetainedIterate(hints)` / `retainedIterateSaved` | the relaxation's probe checkpoint |
| `deferSimplexDualExport` | the relaxation's deferred dual export |
| `shareSimplexDataFrom` | the object LP's copy recipe (`copyFrom`): the copy shares the engine's LP table |
| `dropSimplexRetainedStates` | the object LP's option setters (`setOption`, `passOptions`) and every option written from outside |
| `simplexCrossedBounds`, `directSimplexPathAdmissible` | the routes' host (the crossed count is kept exact across bound edits; the large-value scan is cached until a matrix edit) |
| `getSimplexOwnBasis(basis, handed_out)`, `setSimplexOwnBasis(basis, done)`, `getBasisStatus(var)`, `basisStatusIsBasic(var)` | the LP relaxation's basis reads and sets: the tree's bases in the engine's form (below) |

### The implementation's own basis form

The tree keeps its node bases in the neutral `LpBasis`, the form the
engine's retained states use. Through the object's `HighsBasis` a read cost
an export and two conversions and a set two conversions, a consistency scan
and a copy. The retained-state interface therefore has an own basis
form, the neutral `LpBasis` of `beers/lp/LpTypes.h` with its tag in the
payload fields, which the object hands through by reference and never
reads (`getSimplexOwnBasis(basis, handed_out)`,
`setSimplexOwnBasis(basis, done)`). Without a retained-state interface
both calls decline and the caller takes the plain path. The calls of the
implementation:

| call | answer |
|---|---|
| `readOwnBasis(basis, handed_out)` | while a retained state holds the object's basis and the object's basis is pending: the statuses the export would write, `valid`, `exact`, and the tag `getBasisTag` would give, written into the caller's basis (handed out: the state is remembered as handed out, as after `getBasisTag`; otherwise a read of the statuses alone, as from `getBasis`); false otherwise, and the caller reads `getBasis()` |
| `ownBasisStatus(var, status)` | the same, one status, without an export |
| `ownBasisBasic(var, basic)` | whether that status is `kBasic`, without what only a nonbasic status needs (the side of a fixed variable, from its dual); `Highs::basisStatusIsBasic(var)` uses it, else `getBasisStatus(var) == kBasic` |
| `beginOwnBasisOffer(basis, converted, consistent)` | `beginBasisOffer` with the tag the basis carries; true when a retained state took an exact basis (with `isBasisConsistent` of its statuses in `consistent`): the object then installs it as `setBasis` installs an exact basis (the consistency check, the flags, `newHighsBasis`) without copying the statuses, which stay pending with the state; false: `converted` holds the basis as a `HighsBasis`, which the object installs as before. `endBasisOffer` follows either way |

Where the implementation has no own form, does not hold the basis or the
object's basis is not pending, every call falls back to the object's basis,
so the answers are the same as through `getBasis`, `getBasisTag` and
`setBasis(basis, tag)`.

`BeersSimplex::routes()` (through `Highs::simplexSolver()`) gives the routes
to tests and diagnostics (the request dump's engine counters, the routes
report); no solve path uses it.

### Without retained states

The object reads its solver's retained-state interface once per build of
the solver (`Highs::simplex_retained_`, from `retained()`). Where it is
`nullptr` (the built-in, and any implementation without retained states)
each call site answers for it:

| retained-state call | object call sites | answer without retained states |
|---|---|---|
| `setClass` | `selectSimplexSolver`, `setSimplexClass` | not called (the class is kept in `simplex_class_`) |
| `shareFrom` | `shareSimplexDataFrom` | not called unless both objects have retained states |
| `takesHints` | `simplexTakesHints`, `resolve` | false |
| `answerNote` | `simplexAnswerNote`, `resolve` | the default note (`kGeneric`, no work stop, step work 0) |
| `answerVector`, `mutableAnswerVector` | `getSolutionVector`, `mutableSolutionVector` | none: the part is exported |
| `answerObjective` | `simplexAnswerObjective` | false (info's objective) |
| `basisTag` | `getBasisTag` | false, the tag empty |
| `beginBasisOffer`, `endBasisOffer` | `setBasis(basis, tag)`; `endBasisOffer` also `setSimplexOwnBasis` | not called |
| `readOwnBasis`, `beginOwnBasisOffer` | `getSimplexOwnBasis`, `setSimplexOwnBasis` | declined (false, `done` false) |
| `ownBasisStatus`, `ownBasisBasic` | `getBasisStatus`, `basisStatusIsBasic` | the status of the object's basis |
| `keepStart`, `releaseStart`, `preferStart` | `keepSimplexStart`, `releaseSimplexStart`, `preferSimplexStart` | not called |
| `retainedBytes` | `simplexRetainedBytes` | 0 |
| `putRetainedIterate`, `retainedIterateSaved` | `putRetainedIterate`, `retainedIterateSaved` | `kWarning` (nothing saved), false |
| `deferDualExport` | `deferSimplexDualExport` | not called |
| `dropRetainedStates` | `dropSimplexRetainedStates`, `clearSolver` | not called |
| `partsKeptAcrossEdits` | `addColsInterface`, `addRowsInterface`, `deleteColsInterface`, `deleteRowsInterface`, `changeCoefficientInterface` | none: every pending part, or the basis for the coefficient edit, is exported first |
| `hasIterateToPut` | `putIterate` | `hasInvert()` of the solve interface |
| `basisInverseRowDense`, `reducedRow`, `reducedColumn` | `getBasisInverseRow`, `getReducedRow`, `getReducedColumn` | computed by the object from `basisSolve` |

## LPs on their solver objects

`BeersObjectLp` is the per-solve recipe every LP of the MIP and bilevel
layers shares. It either borrows the owner's `Highs` (the LP relaxation:
`optimizeLp()` as entry, solves untimed unless a diagnostic reads the wall)
or owns one (every other LP: silent, `infinite_bound` = `kLpInfiniteBound`,
`run()` as entry, every solve timed in `LpSolveResult::seconds`).

| LP | file | set-up | entry | clock |
|---|---|---|---|---|
| LP relaxation | `beers/forked/mip/HighsLpRelaxation.cpp` | `setUpRouted` (host's options), barrier solver, simplex tuning | `optimizeLp` | ticks |
| face LP | same | `setUpRouted` | `run` | ticks |
| root race lane / its engine finish | same | host simplex solver, tuning, callback chain (end of IPM) / `setUpRouted`, tuning | `run` | ticks |
| interior point recovery | same | host simplex solver, profiling, barrier solver | `optimizeLp` | ticks |
| SD root probe, extended formulation | `beers/mip/SdRootAggregate.cpp` | `setUpRouted` with the cold route on, the host simplex solver otherwise | `run` | ticks |
| repair LP | `beers/forked/mip/HighsMipSolverData.cpp` | as the SD LPs, class `repair` | `optimizeLp` | ticks |
| λ-cleanup LP / its elastic repair LP | `beers/mip/LambdaCleanup.cpp` | `setUpRouted` / `set_up_owned_lp` (class `user duals`) | `run` | ticks |
| auxiliary LPs (DVS, completion, polish, strategy cuts, user duals) | `beers/data/aux_lp.*` (`make_aux_lp`) | engine routes when the owner's control routes it, auxiliary preset, host simplex solver, owner's class | `run` | auxiliary |
| follower unboundedness direction LP | same (`make_owned_lp`) | as above without the preset | `run` | ticks |
| PADM continuous blocks | same (`make_lp_from`), `beers/padm/padm_block.cpp` | engine routes with `bilevel_node_lp_padm_blocks`, class `padm block`, the block's options | `run` | block |

Each set-up keeps the order in which the LP interface's HiGHS adapter made
it (class, cleanup lane, auxiliary class, host simplex solver, entry,
profiling), so every LP is set up as before.

**One solve** (`BeersObjectLp::solve`):

1. The work stop on the LP's clock: `effort()` at the call plus the
   request's `work_limit`, or its `work_deadline`, whichever is tighter.
2. Refused before any work (`kError`, native status -1): a work limit for a
   method that counts none of its work (`honoursWorkLimit`: dual and primal
   simplex, barrier only through its crossover clean-up, never the analytic
   centre), an interrupt flag for a method that polls none
   (`honoursInterrupt`), a cutoff when maximising.
3. The thread policy of the settings (`kSerial`: `threads` =
   `auxiliarySolveThreads()`, `parallel` off; `kFixed`: the given count),
   written only when it changes.
4. The request's option overrides (time limit after the time already
   spent, cutoff, iteration limits, presolve, crossover and its clean-up,
   method) with their restore, and the callback for the work stop, the
   interrupt flag and an owner's callback chain: made before the call, or,
   for a simplex request on an LP with routes, by the object when a solve
   reads them (`BeersSimplexRequest::set_up`).
5. Under the auxiliary and the block clock a work stop also bounds the LP
   presolve (`setPresolveWorkLimit`, what is left of the stop in presolve
   units).
6. `Highs::resolve` for a simplex solve or any request of an LP with
   routes, `run()` / `optimizeLp()` otherwise.
7. The status mapping (`mapResult`): `kModelEmpty` is optimal or
   infeasible by the row bounds, an interrupt by the object LP's own work
   stop is `kWorkLimit`, a failed call reports nothing, an unanswered
   request is `kUnknown` with the trivial bound, an answer of the engine's
   own path carries its route and largest step.
8. `LpSolveResult::work` = the clock's difference; the request dump and
   the slow-solve log see every exit.

**Clocks** (`BeersLpWorkClock`): `kTicks` is the object's synthetic tick
counter; `kAuxiliary` adds 0.36 per scanned entry, 39 per presolve and 0.85
per postsolve work unit and, per model load or add, 15 per entry plus 980
per call; `kBlock` (`blockWorkOf`) is the ticks plus the build ticks / 64,
0.25 per scanned entry, 26 per presolve and 0.73 per postsolve work unit.
The engine's routes charge their work into the object's tick counter, so
every clock sees it once.

**Checked edits and loads**: `addRows` / `addCols` refuse vectors whose
starts do not tile the entries, whose indices are out of range or repeated
within a vector, or whose values are not below `kLpLargeMatrixValue`
(nothing is added); `loadModel` (`LpModel`) and `loadLp` (`HighsLp`)
refuse an inconsistent model, invalid bounds or a non-continuous HighsLp.
Options set from outside (`setOption`, `passOptions`) drop the simplex
solver's retained states first and keep `infinite_bound`.

**Basis exchange** in the tree's form (`LpBasis`, with the payload tag of
the state it was handed out from) goes through the simplex solver's own
form where it holds the basis (`getSimplexOwnBasis` /
`setSimplexOwnBasis`), the object's `HighsBasis` otherwise
([The implementation's own basis form](#the-implementations-own-basis-form)).

**Tests**: `beers/check/TestBeersObjectLp.cpp` (the recipe on synthetic
and real solves under both selectors), `beers/check/TestBeersObjectLpCalls.cpp`
(every edit, view and solve against a raw `Highs`, limits, clocks,
refusals, the call patterns of the MIP's and the heuristics' LPs; through
the test fixture `BeersTestLp`, which gives the tests their call forms),
`TestAuxLpWork.cpp` (the auxiliary clock), `TestPadmBlock.cpp` (the block
clock).

## Ownership and lifetime

- The object owns the model, `basis_`, `solution_`, `info_`,
  `model_status_`, options, callback, timer, the presolve flow and the
  postsolve stack. The implementation owns what a simplex keeps between
  solves (for the built-in: the `HEkk` instance's factor, simplex basis,
  edge weights, ray records, saved iterate, tick counters and statistics;
  for the engine: its `DualSimplex` with the loaded LP and state, the edit
  log, the held-back answer, the saved iterate and its work clock).
- `Highs::simplex_` is a `std::unique_ptr<BeersSimplexSolver>`, built by
  `Highs::selectSimplexSolver` ([Selection](#selection)). The built-in
  holds a reference to the object's `ekk_instance_` member, which stays
  where it was; `simplex_` is declared after it.
- Because the implementation refers to members of its object, `Highs` is
  neither copyable nor movable (copy and move are deleted). Clones of an
  LP stay recipes (options, model and basis passed to a fresh object), as
  `BeersObjectLp::copyFrom` does; the fresh object builds its simplex solver
  from the options it is passed.
- `HighsLpSolverObject` carries `simplex_` (the object's solver) next to
  `ekk_instance_`, and `simplex_solve_kind_`, which `Highs::callSolveLp`
  sets from its `kind` argument (default `kIncumbent`).

## Selection

The object builds its simplex solver from `bilevel_simplex_solver`:
`highs` builds `HighsSimplex` over its `ekk_instance_`, `beers-lp` (the
default) builds a `BeersSimplex` through the registered factory. It does so
at construction and after every option change (`setOptionValue`,
`passOptions`, `resetOptions` all end in
`optionChangeAction`, which calls `selectSimplexSolver`); when the value
selects the implementation it already has, nothing happens (one string
compare). On a switch the current implementation first exports what it
still holds back and is cleared; the new one starts without retained data.
The object's own state (model, basis, solution, info) is kept.

**Layering.** Neither `beers/forked/` nor the vendored `third_party/highs/` names an engine
header. The interface header
declares the hook `setBeersSimplexFactory` / `beersSimplexFactory`
(`BeersSimplexFactory`, a plain function pointer, constant-initialised to
none, `beers/forked/lp_data/BeersSimplexSolver.cpp`); the engine layer registers
`createBeersSimplex` when the library is loaded, from a static object in
`beers/lp_iface/BeersObjectLp.cpp`. So the engine layer depends on the
interface, the solver object (`beers/forked/`) on the hook only. That translation unit is linked
whenever an LP of the MIP or bilevel layer is (each is a `BeersObjectLp`),
so a static library keeps the registration as well. The engine layer is compiled into every build of the
library: the `beers` binary links `libbeers` (shared by default);
in a static link the registration's translation unit is pulled in through
the MIP layer (not built or checked here). Without a registered factory `beers-lp` builds
`BeersSimplexUnregistered`: every solve and basis install fails with
`kError` and the log line "no Beers LP engine is registered", never a
built-in solve; an object built before the registration (during static
initialisation, say) re-selects at every solve entry and so takes the
engine at its first solve after it.

**While a solve runs.** A user callback may change the option during a
call into the simplex solver; the object does not rebuild then (it would
delete the running solver): the rebuild happens at the next solve entry
(`callSolveLp`, `resolve`, a basis install). Rejecting the change was not
chosen: `setOptionValue` from a callback is legal for every other option.

**Objects inside a run.** Every solver object takes the selector of its
host: options passed on (`passOptions`, sub-MIPs, clones, PADM blocks) carry
it, and the LP factories that build an object for a host without passing
its options (`BeersObjectLp::setUpRouted`, the auxiliary-LP factories, the
SD root probe and extended formulation, the root race and recovery lanes,
the repair LP) give the object the host's value
(`BeersObjectLp::selectSimplexSolver`); so do the object's own helper objects (the
`repairSolution` clone of the callback, the analytic centre's object). The route tally checks it: under `highs` the LP routes
block shows no engine solve in a solver object (ctests
`beers_lp_builtin_simplex_*`, which forbid the block), under
`beers-lp` no built-in solve (`beers_simplex_never_builtin_*`).

**The HiGHS `third_party/highs/check/` suite** tests the built-in simplex (iteration counts,
edge weights): its unit-test main (`third_party/highs/check/TestMain.cpp`) pins every
option set of its process to `highs` through
`beers::core::set_simplex_solver_process_default`. The same unit
tests run against the engine with `unit_tests --simplex-solver beers-lp`
(ctest `beers_lp_conformance_highs_suite`, label `beers_lp_conformance`):
of the 259 cases of `unit_tests`, 251 conform (the 15 ray cases: 12). The
project's own Catch cases (the object-LP cases, the engine's services and
implementation-neutral forms, `[beers_simplex_services]`,
`[beers_simplex_neutral]`) are the 100 cases of `beers-unit-tests`
(`beers/check/`), whose runner `beers/check/BeersTestMain.cpp` pins the
simplex solver the same way; ctest `beers_unit_tests` runs them under
`highs`, `beers_unit_tests_beers_lp` (label `beers_lp_conformance`) 98 of
them under the engine. The 10 left out of the two engine runs assert what
only the built-in does, each with the assertion that fails under the
engine:

| case | assertion | what the engine does |
|---|---|---|
| `simplex-stats` | `col_aq_density > 0` (and the other three densities) | the record is kept, the densities are not measured (0) |
| `filereader-edge-cases` | adlittle `simplex_iteration_count == 87` | 97 |
| `check-set-lp-solution` | from the saved optimal solution fewer iterations than from scratch (98 < 97) | the basis the object builds from the solution (`basisForSolution`) is completed by the engine's factor, not the built-in's, and the engine takes about as many iterations from it as from scratch (adlittle 98 against 97); the answer is optimal with the same objective |
| `get-fixed-lp` | the fixed LP from the retained MIP solution in 0 iterations | 4, from the engine's completion of the same basis |
| `user-small-cost-scale` | the slack vertex `(0, 0)` with costs scaled by `2^-30` | `(40, 20)`, the vertex of the unscaled optimum; both optimal within the dual tolerance of the scaled LP |
| `Rays` | no immediate dual ray for a primal and dual infeasible LP | the engine proves infeasibility with its verified ray at once |
| `Rays-galenet` | the ray satisfies the sign rules of the final basis's statuses | a valid Farkas ray that is not a row of `B^-1` of the final basis |
| `Rays-464a` | the primal ray known only on the second request | known at once (certified) |
| `simplex-resolve-matches-run`, `-optimizelp` | the solver is `HighsSimplex` (`dynamic_cast`) | tests of the built-in's resolve; the engine's direct path has `beers-simplex-lazy-contract` |

The neutral forms (`beers/check/TestBeersSimplexNeutral.cpp`, under both
simplex solvers) keep what holds for any correct simplex: the answers'
status and objective (`user-small-cost-scale`, `get-fixed-lp`,
`check-set-lp-solution`), rays that prove what they claim whichever basis
they came with (a Farkas test without the basis; `checkPrimalRayValue`).
The project's `LpIfaceLimits` (the cutoff in the clean-up solve
after presolve) and `LpIfaceDualVertexPattern` (the built-in's unsorted
FTRAN index order) check the built-in's behaviour under `highs` and the
neutral property under `beers-lp`. gas11 (`LP-gas11`, `Rays-gas11`)
conforms since the engine's Unbounded tolerance claim
([beers_lp.md 2.7](beers_lp.md#27-certificates)). The
Beers test binaries that use the built-in simplex as their reference (the
cold route's reference clean-ups, the primal engine's native reference,
the built-in's work clocks) pin their process the same way.

## The engine implementation (`BeersSimplex`)

| method | answer |
|---|---|
| `solve(kind)` | every kind of the skeleton. The LP is loaded into an engine of its own (the configuration of an engine that answers alone: certified infeasibility, the standalone recoveries, entry perturbation, the engine's own restarts before a decline), reloaded when the LP object, a structure edit, the sense, the offset, a tolerance or the seed changed. Start: the engine's own state of its last answer (warm, every bound and cost compared with the state), else the object's basis (an alien one repaired by the engine's factor), else the slack basis. Method: primal phase 1 and 2 for the primal settle; primal phase 2 from a primal feasible start, else the dual path, for the two clean-ups and for a primal request with a start; the dual path otherwise. A dual path that gives up is tried once more by the primal simplex (an unbounded LP ends there with a verified ray). Limits as the built-in reads them: `simplex_iteration_limit` (cumulative over the run), `time_limit` on the run clock, `objective_bound` as a cutoff when minimising; the object's simplex interrupt callback is polled once per iteration. Results into `basis_`, `solution_`, `info_` (iteration count, objective of the end point, every KKT measure, solution statuses) and the model status |
| unanswered | what the engine leaves without an answer (a decline after its recoveries, the engine's iteration cap, an LP it refuses to load such as one with non-finite costs) is model status `kUnknown`, solve status `kWarning`, the basis the attempt reached, no valid solution. Of the presolved LP the values stay valid, so postsolve and the clean-up solve of the original LP from the postsolved basis run (the object's second chance) |
| `resolve` | the direct path when `direct_path_admissible`: warm from its own state with the bound and cost edits of its edit log (complete only from a direct answer on: the skeleton's entries write the LP in place without a hook, so the first direct answer after one compares every bound and cost), else from the object's basis; limits of the completed request; the run clock started; info written as the skeleton writes it (`lpKktCheck` on the answer's vectors); every part held back and exported on demand. Otherwise the skeleton (`run()` / `optimizeLp()`), whose solves reach `solve(kind)` |
| edit hooks | bound and cost edits feed the edit log (`DirtySet`); adds, deletes, a coefficient and scaling mark the LP for a reload (start from the object's basis, which the object keeps in step); sense and offset are compared at each solve (no hook needed), integrality is not part of an LP solve |
| `onNewBasis` | the next solve starts from the object's basis unless it has the engine state's statuses |
| `onLpRewritten` | reload at the next solve (the ray records stay: the rewrites around a solve leave its answer standing) |
| `onAddRows` | the rows are appended to the loaded LP in place (`DualSimplex::appendRows`: new basic logicals, the state stays warm) when the engine holds the incumbent's state; otherwise a reload |
| `clear` / `invalidate` | drop the engine (and the held answer, the saved iterate) / mark its state unusable |
| `formBasisAndFactor` | installs the object's basis in the engine; an alien basis (any statuses of the LP's dimensions, also one without a basic variable or a singular one) is completed and repaired by the engine's factor and written back; an exact basis must factor as it is |
| `hasInvert`, `basicIndex`, `isNonbasic` | from the engine's live state |
| `basisSolve`, `basisInverseRow` | the engine's solves in original units, mapped to the object's basis matrix (logical column `+e_i` against the engine's `-e_i`: the entries of basic logicals change sign) |
| `basisCondition` | Hager's estimate of `||B^-1||_1` times `||B||_1` (exact: one solve per column), as the built-in computes it, on the unscaled basis matrix; on the same basis the exact value equals the built-in's (afiro, avgas, israel, shell: equal to 10 digits, the estimates too; `beers-simplex-basis-condition`). While the routes hold the live factor (a routed LP after a hinted solve), both are the exact value from every row of `B^-1`, which is what the routes serve |
| rays | both records are cleared at the start of every `solve` and `resolve`; an Infeasible answer records the engine's verified Farkas ray as the dual ray's values (the object's convention: the engine's multipliers negated), an Unbounded answer the engine's certified primal ray. The object reads the dual ray through `dualRaySparse` (never through `basisInverseRow`, which always gives a row of `B^-1`) and the values. The rays are not a row of `B^-1` of the final basis |
| `putIterate` / `getIterate` | an engine checkpoint of the live state; restored as the live state when the LP is unchanged in structure, else its basis is the start of the next solve |
| clocks | `cumulativeSyntheticTick` = the engine's iteration solve work at the node route's calibration (`kBeersLpTickScale`), its own solves' and the routes' answers' together (the routes charge each answer all-in: its iterations, refactors and pricing at that scale, the same charge the caller's effort clock books); `cumulativeBuildSyntheticTick` = the basis-matrix entries of each basis installed for the object (`formBasisAndFactor`); refactors inside a solve and pricing scans are not booked apart (`cumulativeScanWork` stays 0) |
| `hasInvert` and the services on it | never for the presolved LP: a factor of the presolved LP (after a presolved solve whose postsolve fails, say) is not served for the incumbent LP |
| `dualEdgeWeights` | the dual steepest-edge weights of the factor the other services serve (the routes' live state while they hold one, else the engine's own state), one per basis position in the order of `basicIndex()`, as the engine's last solve or install left them: in the engine's own scaled units and exact or updated as its weight rule keeps them, as the built-in's are its own scaled weights; `nullptr` without a factor or while the live state is pending. On an LP the engine does not scale, the weights of a freshly installed basis equal the squared norms of the rows of `B^-1` (`beers-simplex-dual-edge-weights`). A solver path reads them: the tableau separator ranks its candidate rows by them when it has more candidates than tries, so trees of `beers-lp` runs can change where that happens |
| statistics (`stats`, `reportStats`) | the record of the last solve of this implementation (`HighsSimplexStats`, as the built-in keeps one per simplex solve): `valid`, the solve's iterations (its attempts together), its factor builds (a basis install's build counts to the next solve), the fill of the last build (entries of L and U and the pivots), the entries of the basis matrix it ended with; the four densities are 0 (the engine does not measure the densities of its FTRAN, BTRAN, PRICE and DSE results). The routes' answers are solves of their own engines and are not in the record. Updated at each work charge, so a reference to the record taken before a solve reads the solve after it; initialised (not valid) when the solver data is cleared or invalidated, as the built-in's. The report prints the record (`HighsSimplexStats::report`) |
| `retainedDataOk`, `factorRowCompatible` | true unless a live factor has another row count |

Unavailable, answered as such:

| service | caller's observable behaviour |
|---|---|
| the factor pivot threshold handed to the post-postsolve clean-up | none (`pivotThresholdAfterSolve` false) |

## What goes through the interface so far

| group | sites |
|---|---|
| solve entry | `solveLp` (`HighsSolve.cpp`): the simplex path and the interior point clean-up |
| retained-data lifecycle around the presolved LP | `Highs::optimizeModel`: the LP names, `clear` before the presolved LP and when no postsolve follows, the pivot threshold handed to the clean-up solve, `invalidate` before the clean-up solve and when the caller finishes an interior point solve; `Highs::callRunPostsolve`: `invalidate` and the LP name |
| solver object | the three `HighsLpSolverObject` constructions (`callSolveLp`, alien `setBasis`, `getBasicVariablesInterface`) |
| model edits and the simplex basis | every edit in `HighsInterface.cpp` (adds, deletes, costs, bounds, coefficient, scaling), `clearSolver`, `invalidateEkk`, `newHighsBasis` |
| factor, rays, iterate, clocks, checks | every remaining use, see the services table |

Outside `third_party/highs/highs/simplex/`, `ekk_instance_` is now named only where the
built-in needs it: the member of `Highs`, the built-in's construction and
the built-in itself (`HighsSimplex.{h,cpp}`), and the
`HighsLpSolverObject` field with the object's four constructions of the
solver object, because `solveLpSimplex` (`third_party/highs/highs/simplex/HApp.h`) and
`formSimplexLpBasisAndFactor` read the instance from it. The ctest
`beers_simplex_interface_access` (`beers/check/check_simplex_access.py`)
fails on any other use. The field can go once the built-in owns its
`HEkk`.

## Behaviour

Under `bilevel_simplex_solver=highs` the interface is a forwarding layer:
trees, iteration counts, tick clocks and log lines are unchanged. Under
`beers-lp` every solve that reaches a solver object's simplex solver is an
engine solve: the routes' answers, the solves they leave to the object, the interior point
clean-ups (`mip_lp_solver=ipm`), sub-MIP and auxiliary objects, plain LPs
and MIPs through the library, and the bases a caller sets with
`setBasis` that need a repair. Where such solves or repairs occur the trees
may differ from the built-in's; the solving report's LP routes block counts
them (`engine simplex in solver objects: N solves (U unanswered), I it, R
basis installs`) next to the built-in simplex row, which reads 0.
