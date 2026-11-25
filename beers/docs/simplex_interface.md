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

Still direct `ekk_instance_` accesses, to move later: model-edit
notifications and the simplex basis bookkeeping (`HighsInterface.cpp`,
`clearSolver`, `invalidateEkk`, `newHighsBasis`); basis install and factor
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
