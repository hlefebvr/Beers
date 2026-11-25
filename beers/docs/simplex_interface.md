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
`beers-lp`. The only new cost is one virtual call per forwarded site.
