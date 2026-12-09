# Node-LP performance investigation

This plan concerns serial node-LP reoptimization in the complementarity
branch-and-bound solver. It is an investigation sequence, not evidence of a
speedup or a commitment to replace HiGHS's simplex implementation.

Everything this plan built sat inside the tuned `highs` LP backend (the
fork's `HEkk`/`Highs`) and is gone: the in-tree LP solver is pristine HiGHS
1.15.1 plus work counters, three correctness fixes and the bilevel/MIP
functionality ([untuned_lp_side.md](../untuned_lp_side.md)).

## First milestone: capture, replay, and scoped measurement

The first implementation changes diagnostics only. Capture a sequence of
solves on the main resident LP relaxation, marking actual tree evaluation
separately from root and auxiliary work. Preserve intervening solves on that
same resident solver: dropping them can change the starting basis of the next
tree solve. Independent follower, heuristic, probe-copy, and cleanup solvers
are outside this first trace.

Each trace needs:

- A model, basis, and effective node-LP options at the initial anchor.
- Subsequent column- and row-bound changes, including releases on backtrack.
- Explicit basis reinstalls and solver resets; equality of basis statuses
  alone does not show whether a factorization was discarded.
- Objective cutoff and iteration-limit settings used by the solve.
- New anchors when structural or unsupported state changes require an epoch
  boundary, with these boundaries counted and explained.
- Source solve status, objective where meaningful, iteration count, and
  timing categories for comparison and diagnostics.

Replay keeps one resident solver within each epoch. It must not install a
basis or reload a model before every bounds-only solve unless the source did
so. Cold anchor/factorization work is reported separately from subsequent
reoptimization. Bound APIs can normalize nonbasic statuses themselves; that
normalization must not be mistaken for an external basis reinstall.

Capture is opt-in and may be expensive. Capture wall time is not a solver
performance measurement. Replay excludes trace parsing, file I/O, and result
validation from the timed solve region. The disabled capture path must avoid
model scans and allocations. This first version is single-threaded; it must
clearly refuse a parallel trace rather than emit an interleaved workload.

Factors, accumulated update history, perturbations, and tie-breaking state
may not be reconstructible from portable model/basis anchors. Replay is
therefore a controlled workload, not a promise of identical pivots or exact
source timings. Anchor costs, restoration frequency, deviations, and failures
belong in its report.

The existing `BEERS_NODE_PROFILE` counters are useful, but the low-level
accumulators are process-wide. Subtracting all HEkk time from a tree-only
total does not give a valid overhead estimate. New measurements must keep
compatible solve scopes and distinguish setup, reconstruction/rebuild,
pricing, basis solves, updates, and cleanup to the extent instrumentation
supports them.

Validation includes an enabled/disabled solve control, a trace that actually
captures tree records, warm bounds-only replay, fixed columns, pinned rows,
released bounds, structural epochs, resets, and deliberate record corruption
that the validator rejects. Agreement with the same HiGHS code is a replay
test, not independent evidence of numerical correctness.

## Diagnose before choosing an optimization

Select instances across small sparse, large or dense, degenerate, infeasible,
and long-tree workloads. Do not select only instances on which a candidate
wins. Report the rows, columns, nonzeros, fixed nonbasic columns, basis
restorations, and iteration distribution, as well as time per LP solve.

Separate four possible causes:

1. Fixed setup/reconstruction cost on zero- or few-pivot solves.
2. Pricing and reduced-cost update work on ineligible columns.
3. Basis factorization, updates, and triangular solves.
4. Excess iterations, degeneracy, and numerical cleanup.

Input matrix density alone is insufficient to select a dense algorithm.
Basis-factor fill, transformed-vector density, active-column count, and
matrix size also matter. Sparse/dense path selection already benefits from
the fork's carried density estimates.

## Specialize incrementally inside HiGHS

The first measured candidate is [eligible-column cutoff pricing](node_lp_cutoff_pricing.md).
It targets the exact cutoff calculation identified by source-scoped profiling;
its local gain is modest and does not settle the backend decision.
The next candidate is [ordered row cutoff pricing](node_lp_ordered_pricing.md),
which uses sparse BTRAN vectors to avoid dense column scans while retaining
original column confirmation for every proposed cutoff.
[Native reconstruction profiling and cutoff-return reuse](node_lp_reconstruction.md)
now attribute the remaining warm setup/cleanup work. The narrow reuse candidate
eliminates duplicate return pricing, but its net timing evidence is mixed.
A separate proof-local row-max scan avoids 13 temporary row-matrix builds in
the dense pilot and lowers restored-call time locally. Broader basis-only
row-storage reuse still needs memory, ordering and invalidation analysis.
[Persistent HEkk state](node_lp_persistence.md) then removes repeated
per-solve work (solve-error checks, basic-value computations, row-wise matrix
rebuilds) behind separate gates, with measured applicability; its two
rounding-changing gates (primal delta, perturbed-dual reuse) were removed on
2026-10-16 as inert in a seed-paired set50 evaluation
([measured negatives](../measured_negatives.md#node-lp-matrix-bookkeeping)).
[Ordered row PRICE in `computeDual`](node_lp_dual_row_price.md) prices
reconstruction through the resident row matrix, and the
[positioned partition update](node_lp_ar_position_update.md) removes the
per-pivot row scans of `HEkk::updateMatrix`; both are bitwise identical to
the code they replace.
A re-profile of PR #19 (in [the update contract](node_lp_ar_position_update.md))
puts the remaining tree time elsewhere: dual pivoting on large sparse LPs
(drayage: 66% of the tree, DSE FTRAN 20%), the λ-cleanup auxiliary LP
(12-23%; on drayage each call adds an unscaled cleanup re-solve), λ-probe
domain propagation (20-35% on xuLarge1000 and OR30x250) and, on dense
models, domain backtracking. Incremental bound application in
`initialiseForSolve` has at most 0.3-0.6% of tree time to remove.

The first specialization reuses the existing dual simplex and factorization:

- Keep the solver state persistent across unchanged-matrix/cost solves.
- Apply changed bounds to the existing work arrays and feasibility data.
- For changes to nonbasic values, update basic values from their aggregate
  RHS delta instead of reconstructing all nonbasic contributions.
- If only a basic variable's bounds change, initially update its feasibility
  information without changing its value.
- Price eligible nonbasic columns; fixed nonbasic columns cannot enter, but
  their reduced costs must be refreshed when they become movable again.
- Retain scaling and avoid repeated whole-matrix scaling passes where the
  measured cost justifies the architectural change.

For an unchanged basis, one nonbasic value change satisfies
`delta_x_B = -B^{-1} a_j delta_x_j`. This does not authorize skipping primal
maintenance: dual simplex still needs basic primal values to find violated
bounds. Fixed basic variables and pinned row logicals remain part of the
basis until valid pivots replace them.

Use explicit validity guards and the ordinary reconstruction/recovery path
after structural changes, unsupported basis restores, perturbation changes,
or numerical uncertainty. Releasing a fixed nonbasic column can expose a
reduced cost with the wrong sign: unchanged matrix and costs alone do not
guarantee dual feasibility after every backtrack. Refresh its reduced cost,
check feasibility, and use ordinary recovery when required. Initially gate
each optimization independently so
its mechanism, correctness, and payoff can be measured.

Objective-bound termination already exists in HiGHS. Preserve its valid
pruning bounds and numerical checks; early cutoff is a requirement of the
specialized path, not a new algorithmic contribution. Keep node-local row
pins local when deriving proofs. Fixing a multiplier does not remove its
associated primal constraint.

## Compare alternatives and decide whether to build a backend

Once traces and controls are credible, compare the same update workload with
an appropriately configured SoPlex or CPLEX LP interface where available.
An external SOS1-KKT MIP reference is useful for independent correctness, but
its nodes-per-second is not a controlled comparison of our node LP engine.

Dense pricing or dense factorization kernels are separate experiments,
triggered by measured workload properties. The removed explicit-inverse
dense kernel in [dense_kernel.md](dense_kernel.md) never recorded a win;
revisiting a different dense kernel needs a stated difference and measurement.
The rejected node-block decomposition and other negatives in
[measured_negatives.md](../measured_negatives.md) remain relevant.

Build a separate node-LP backend only if the measurements show substantial
remaining costs that incremental changes cannot reasonably remove. Its
initial contract can be narrow: warm serial reoptimization with a fixed
matrix/cost within an epoch, bound changes, and objective cutoffs. Keep HiGHS
for initial anchors, structural transitions, and recovery. Besides solution
values, integration needs usable bases, reduced costs, basis solves/tableau
access, infeasibility information, and compatible effort accounting.

Every candidate first passes replay correctness checks, then matched full
solver runs. Faster LP kernels can return different vertices of the
degenerate optimal face, changing complementarity branching and tree size.
Report LP time, iterations, node count, total time, solved/gained/lost sets,
and correctness flags separately; use paired seeds where trajectories move.

Benchmark operations and current baselines belong to the evaluation
repository. Follow its current `AGENTS.md` and curated-benchmark skill, use
immutable executable/library pins, and query its live database. Do not add
timing load while another campaign is active on the reference machine. Local development
and functional replay validation can proceed independently.

## Responsibilities and deliverables

One implementation agent owns the bounded capture/replay diagnostic and its
tests in a task-owned feature worktree. The coordinating agent owns the
contract review, measurement interpretation, and decisions about subsequent
optimizations. The first PR establishes the measurement tool; it makes no
solver speedup claim. Subsequent PRs each contain one measured optimization
or a separately justified backend experiment.

Related: [LP groundwork](../lp_groundwork.md),
[node-LP fast lanes](node_lp_fast_lanes.md),
[solver options](../solver_options.md), and
[row-active branching contracts](../implementation_details.md).
