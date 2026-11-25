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

Still direct `ekk_instance_` accesses, to move later: basis install and factor
(`formSimplexLpBasisAndFactor`, `hasInvert`, basic index), factor solves
and the tableau gates, basis condition; ray records; iterate and warm data
(`putIterate` / `getIterate`, edge weights, phase-1 duals, hot start);
ranging; tick clocks and simplex statistics; the debug consistency checks.
Each of these keeps its current body when it moves; the interface grows
one method family at a time.

## Behaviour

The change is a forwarding layer: trees, iteration counts, tick clocks and
log lines are unchanged under `bilevel_simplex_solver=highs` and
`beers-lp`. The only new cost is one virtual call per forwarded site.
