# Solver flow

What Beers runs, in order, from the command line to the exit code. Verified against the code on `main` on 2026-11-26. When the flow changes, update this file in the same pull request. The project website shows a condensed version of it.

## The problem and the pairs

The leader minimizes c'x + d'y subject to Ax + By ≥ a, where y must be optimal for the follower's LP min { f'y : Cx + Dy ≤ b, l ≤ y ≤ u }. Beers replaces follower optimality by its KKT conditions: follower feasibility, stationarity in the duals λ and µ, and complementarity. Everything is linear except complementarity, and that is not linearized: no binaries, no big-M, no slack variables. Each condition is registered on the model as a pair, in one of two shapes, and branch-and-bound enforces the disjunction.

Equality rows carry no pair, because their duals are free. With k pairs the tree has up to 2<sup>k</sup> leaves, so every reduction below is judged by the pairs it eliminates, not the rows and columns it removes.

- **Row pair (row<sub>i</sub>, λ<sub>i</sub>):** one per follower inequality row; enforces λ<sub>i</sub> · (b<sub>i</sub> − C<sub>i</sub>x − D<sub>i</sub>y) = 0. The primal side is the row residual itself: no slack column, no defining row. Branch: pin the row active, or λ<sub>i</sub> := 0.
- **Column pair (y<sub>j</sub>, µ<sub>j</sub>):** one per finite follower variable bound; enforces µ<sub>j</sub> · (y<sub>j</sub> − l<sub>j</sub>) = 0, mirrored for the upper bound. Branch: pin y<sub>j</sub> at its bound, or µ<sub>j</sub> := 0.

## 1. Front end, before the MIP solver

### 1.1 Options and preset

Flags, `-o` settings, options files and the preset become one ordered list; the last setting of a name wins. Every name and value is checked before anything is loaded.

The preset's settings go first, so anything set explicitly overrides them. A retired environment variable stops the run with a message naming its replacement, so an old script cannot silently measure the defaults. The configuration banner is printed before the instance is read.

### 1.2 Instance load

Reads the `.mps` or `.mps.gz` model and the `.aux` file (BOBILib format). Leader rows are normalised to ≥, follower rows to ≤.

A ranged follower row is refused. A ranged leader row keeps only its ≥ side, with a warning. Every sign test borrowed from the literature has to be read with the ≤ convention in mind.

### 1.3 Leader presolve (`bilevel_presolve_upper_level`)

Bound propagation on the leader rows, at most four rounds, tightens the leader's variable boxes.

Narrower leader boxes narrow the follower's right-hand side b − Cx, which is what the follower certificates in the next steps reason about.

### 1.4 Follower-unboundedness check (`bilevel_follower_unboundedness_check`, on by default)

A recession LP on the original follower data decides whether some leader choice leaves the follower unbounded. If so, the run ends as infeasible.

It runs before any follower reduction and does not depend on the follower presolve. Its budget is `--follower-unboundedness-time-limit` (1 s by default); reaching it ends the run at the time limit.

### 1.5 Follower presolve (`bilevel_presolve_lower_level`)

One pass of rules that exploit follower optimality, which no generic presolve can see. They record facts (pinned bounds, zero duals, pairs to skip) and never delete a row or column.

There is no outer loop: the rules run once, in this order, because each fixing shrinks the boxes the next one propagates over. Some rows change sense to equality; nothing shrinks, so every index stays valid downstream and there is no bilevel postsolve.

1. **Empty follower rows.** A follower row without follower variables constrains only the leader, so its dual is provably removable and is fixed to zero. The row stays enforced.
2. **Duality fixing.** A bound that is preferred at every follower optimum is pinned, and both of its pairs are skipped.
3. **Follower-row propagation.** Interval propagation to a fixpoint (at most 10 rounds and a work limit). Dead rows get λ := 0, forced rows become equalities with a free dual, and released bounds get µ := 0.
4. **Elastic chain.** Propagation on the stationarity system: a λ that must be positive makes its row bind, so the row becomes an equality.
5. **Dominated bounds.** Runs last because it reads the dead-row marks of the two propagation passes. A bound implied by a single row needs no pair; a dual shift certifies it.

### 1.6 KKT model

The high-point relaxation, then the dual block created directly at its derived bounds, then the pairs.

The follower results are facts about the follower LP, so they are collected per dual column first and the dual block is created with them, instead of being built and then overwritten.

1. **High-point relaxation.** Leader and follower primal rows, with the integer variables of both levels relaxed to continuous.
2. **Dual facts.** Sign constraints, then the zero pins from the follower presolve, then closed-form λ bounds (`bilevel_derived_dual_bounds`), then dominated bounds, which must come after the sources that can pin its witness to zero.
3. **Dual block.** Dual columns at those bounds, plus the stationarity rows.
4. **Free duals published.** The duals of follower equality rows belong to no pair; they are handed to the MIP presolve, which can bound them.
5. **Exact strong-duality rows** (`bilevel_sd_exact_row`). The rows are built when two facts hold, whatever their source: the linking leader columns are binary, and every follower row dual that multiplies one has a finite box at this point (after the bilevel presolve and the dual-bound writers of the build, before the MIP presolve: the state the strong-duality template of 1.7 reads). Binarity is answered per column: declared (an integer column of the model with a box inside `[0,1]`; under `-r mip-lp`, where the model keeps the leader's types) or implied by the structure (the certificate of an integral leader polytope, a zero-sum objective and a gated network that is the whole lower level; valid in both relaxations, for all linking columns or none; the columns then become binary columns). The dual boxes are the model's dual columns, lowered by the sources of the dual-bound oracle; the reachability bound of the gated-network structure is one that the oracle hands out only where the linking columns are binary. Each product of a dual and a leader column gets one column and one McCormick row, exact at binary leader values. The rows replace only the root strong-duality block of 1.7: the pairs are registered as usual, everything that works on pairs keeps working (the dual vertex search walks with the integer columns fixed at its start point's rounded values), and the model is marked (`BilevelAnnotations::sd_exact_rows`) so that the generic MIP separators and the stock primal heuristics, which a pair model switches off, run next to the pair machinery. The tree branches on integer columns before pairs, and at an integral leader the rows imply complementarity, so a pair is branched on only where tolerances leave one violated. One limit applies to the generic separators in this mode: a sub-MIP of such a model runs without them (its budget counts LP iterations, not separation work). A mix per term (exact products where the leader column is binary and the dual boxed, the root block for the rest) is a possible extension with no known instances at the moment ([measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-a-per-term-mix-considered-not-built-2026-12-10)).
6. **Pairs registered.** A pair whose dual upper bound or primal residual range is at most 1e-8 is already satisfied and is never created.

### 1.7 Strong-duality template (skipped in exact strong-duality mode)

Installs the recipe for the strong-duality root rows: each product's factors get a box read off the committed bounds, and links whose factor is constant are folded into the linear part.

The template is model content but is evaluated only after the MIP presolve, on presolved boxes that are never looser ([2.8](#28-strong-duality-root-rows-bilevel_sd_root_block)).

### 1.8 Strategy-value root cuts (`bilevel_strategy_value_cuts`, off by default, gated-network instances)

Value-function minorants of the follower, added as rows of the KKT model before it goes to the MIP solver. The step runs only when `bilevel_strategy_value_cuts` is on and the gated-network structure is detected on the instance. It is off by default: on the network-interdiction instances it fires on (`tree-*`, `rndgraph-*`), the exact strong-duality formulation reaches about the same root bound after cut separation without these rows, and the runs are faster without them ([solver_options.md](solver_options.md), the option's row).

1. **Relaxation.** A separate LP: the high-point relaxation with integrality relaxed, that is, the leader's and the follower's primal columns and rows, without the dual block, the strong-duality rows or the pairs.
2. **Separation.** The family is separated exactly at the LP optimum: a dynamic program per tree component with a knapsack over the components for the gate budget, and an enumeration of the admissible regions of cyclic components. No LP is solved to separate.
3. **Loop.** Every violated cut is added to the relaxation and, as a row, to the KKT model; the LP is solved again. The loop ends when no cut of the family is violated, after 400 rounds, or after min(30, max(5, 0.1 × time limit)) seconds.

The cuts are model rows: the MIP presolve ([section 2](#2-mip-presolve-and-the-root-model)) sees them, they are never removed, and they are not separated again at the root or in the tree. They are the closure of the family over the high-point relaxation, not over the root LP.

### 1.9 Heuristic setup

Configures the root engines (PADM, greedy, rounding) and installs the heuristic hook, through which the MIP solver calls them at its own timings.

With every heuristic switched off, no hook is installed.

### 1.10 Handover

The KKT model goes to the MIP solver with the time limit minus the preparation time.

A start solution read through `read_solution_file` is used only as it is: a complete point that satisfies the bounds, rows and integrality becomes the MIP start, which the MIP solver judges on the pairs as well. Any other point is reported as not used; it is not completed, since fixing its discrete columns leaves a model with pairs, not an LP.

## 2. MIP presolve and the root model

The complementarity work is interleaved into the stock presolve rather than bolted on as a separate pass, and the stock rules are gated by pair membership.

### 2.1 Free-dual bounds

A scratch propagation over the rows that hold the follower's free duals commits finite upper bounds on them.

These duals belong to no pair, so the pair rules never bound them. Bounding them first lets the next step prove a follower with an infeasible stationarity system infeasible early, and gives the strong-duality rows finite corners.

### 2.2 Infeasibility prescan (`bilevel_presolve_compl_prescan`)

Read-only, one-hop certificates that the complementarity system is infeasible, before the expensive first sweep.

### 2.3 Initial sweep

One pass of row and column presolve over the whole model.

### 2.4 Main presolve loop

Stock passes with complementarity tightening interleaved, repeated while they make progress.

Pair commits delete no rows or columns, so the loop also continues on complementarity progress; size reduction alone would stop it too early. Dependent equations and dependent free columns never run on a MIP.

1. **Fast loop.** Row singletons, changed rows, doubleton equations, column singletons, changed columns, then complementarity bound tightening.
2. **Substitutions and aggregator.** Conflict-graph substitutions, then the aggregator; a reduction above 5 % restarts the round.
3. **Sparsify,** once.
4. **Parallel rows and columns,** at most five calls.
5. **Strengthening.** Fast loop, inequality strengthening, fast loop.
6. **Complementarity probing,** once, late, propagation only (`bilevel_presolve_compl_probing`). Each pair side is fixed to zero and propagated; bounds valid in both branches are kept, and an infeasible branch fixes the other side.

### 2.5 Complementarity bound tightening (`bilevel_presolve_compl_tightening`)

Inside every fast loop: a scratch propagation over all live columns, pair members included, commits what it proves about the pairs.

Implied bounds are deliberately not recorded for pair members, so ordinary one-hop reasoning misses anything that runs through a member. The scratch pass sees it.

1. **Pairs that can never be tight.** A bound tightened strictly inside a pair's frozen bound value proves the primal side is never zero, so λ := 0.
2. **Dual upper bounds.** Finite upper bounds on the pairs' dual members, tighten-only and committed exactly.
3. **Pair-rule fixpoint.** A side fixed to zero, the partner forced to zero, rows pinned.
4. **Vacuous duals.** λ := 0 where every feasible point maps to one of equal objective with λ = 0, certified row by row.
5. **Pair release.** Pairs whose disjunction is decided are released and dropped.

### 2.6 Stock rules under pairs

Reductions that argue from the leader objective, or from slackness of the relaxation, are switched off or made pair-aware.

1. **Off.** Dominated and forcing columns, dual substitution, dual bound strengthening, stuffing. They reason from reduced costs, which do not govern the follower's dual columns.
2. **Exception.** Plain lock-based dual fixing is allowed on a column that is in no pair and no pair row (`bilevel_presolve_compl_dual_fixing`).
3. **Off case by case.** Implied-equation conversion and the opposite-side substitution in doubletons, which conclude a row is tight from slackness of a relaxation that is not the problem being solved.
4. **Member-aware.** A pair member is never called redundant on a recorded implied bound, nor substituted out as implied-free.
5. **Zero-point aware.** A transform that shifts a column moves the zero that λ · s = 0 refers to; the pair annotation is dropped instead of being silently reinterpreted.

### 2.7 Remap to the presolved model

Slacks removed and the model scaled; pairs, their bound values, the strong-duality template and the capacity links are remapped to presolved indices.

### 2.8 Strong-duality root rows (`bilevel_sd_root_block`)

One LP's duals pick the strongest valid linearization of the strong-duality condition, which is appended as permanent rows.

At any follower optimum the primal and dual objectives agree. That condition is linear except for the products λ<sub>p</sub> · C<sub>p</sub>x of a follower multiplier and a leader expression, which are exactly what branch-and-bound enumerates. Each product has four McCormick overestimators, so the condition yields a family of valid rows, one per choice of facet. The extended formulation optimizes over the whole family at once, and its duals pick the member with the best bound.

The rows are permanent, not pool cuts, so every later root snapshot (first LP solution, root basis, heuristic seeds) is conditioned on them.

The order: derive the corner rows, solve the first root LP with them, test whether the aggregated row could add anything, and only if so solve the extended formulation, append the aggregated row and re-solve the root. No LP is solved without the corner rows.

1. **Fold and cover.** Links whose factor has collapsed to a point join the linear part. One link without a usable facet would make the sum vacuous, so the block is dropped.
2. **Corners.** One row per facet family that every link has, by box arithmetic, no LP.
3. **Single surviving type.** When every link keeps exactly one facet, the extended formulation projects onto one row. With one family on every link it is that family's corner; with different families it is built in closed form (not with `bilevel_sd_root_ef=off`, which keeps corner rows only). No LP is solved in the block, at any model size.
4. **First root LP and test.** The presolved model with the corner rows is solved, and the family is evaluated in closed form at its optimum. If the optimum satisfies the block, the aggregated row cannot add anything beyond the corners: no further LP is solved, and the root LP, which is this LP, starts from its basis. The optimum is kept as a second starting point for the heuristics.
5. **Extended formulation.** Otherwise one LP: the presolved model plus a free zero-cost column per link, every facet row, and the linearized strong-duality row, solved cold.
6. **Dual aggregation.** The block rows combined with the LP's duals. The link columns must cancel exactly; a row where they do not is not a valid projection and is discarded.
7. **Append.** The corner rows, then the aggregated row (when there is one), go into the model before any row-indexed structure is built. The root LP starts from the first LP's basis; with an aggregated row it is a warm dual simplex re-solve across that row.

### 2.9 Setup

Domain and clique structures, plus the λ-cleanup and λ-probe structures. Symmetry detection and conflict analysis stay off on any model with pairs.

## 3. Root node

The stock MIP heuristics cannot produce complementarity-feasible points, so on models with pairs they return at once: trivial heuristics, feasibility jump, rounding, shifting, ZI rounding, RENS, RINS and the feasibility pump. The exception is a model with the exact strong-duality rows of 1.6: a point with an integral leader that satisfies the rows satisfies complementarity, so there the root reduced-cost heuristic, randomized and central rounding, shifting, ZI rounding, RENS, RINS and the feasibility pump run as in a plain MIP, also in sub-MIPs; feasibility jump and the trivial heuristics still return at once. Primal work at the root comes from the bilevel engines below.

### 3.1 Root LP

Dual simplex on the model with its strong-duality rows; primal simplex when every presolved cost is zero, since dual simplex then has nothing to steer by.

The simplex solver of this and every other LP of the run is Beers LP, the project's own dual simplex, by default (`bilevel_simplex_solver=beers-lp`, [beers_lp.md](beers_lp.md)); `bilevel_simplex_solver=highs` selects the built-in HiGHS simplex instead. The interior-point solvers of the race below are not affected.

When the strong-duality block solved its first LP, the root LP is warm-started from that basis instead (with the aggregated row basic, when there is one). Like every root started from a basis, that solve skips the LP presolve. The first LP's simplex iterations and work are counted as the root LP's: they are the yardstick of the root heuristics' work budget.

At `-j 2` and above, the first root solve of a model up to 50 million nonzeros is a race, because no algorithm wins even half of the heaviest roots and the winner is not predictable from size or structure. Dual simplex runs alone for a 1 s grace period, which most roots finish inside; from a seeded basis it starts warm, and a seeded root is raced only when the aggregated row was appended after the first LP (otherwise it is the first LP, already raced). If it is still running, IPX starts cold on a private copy. The first lane to finish wins; the others are interrupted. The strong-duality block's first LP, the only root LP solved from scratch, and its extended formulation are raced the same way, in the order first LP, extended formulation, root, one race at a time; a lane's basis is re-solved warm on the block LP's own object, so the aggregated row comes from a simplex optimum's duals and, at two or more threads, can differ between runs. Roots after a restart and runs that request an interior point root (`mip_lp_solver`) are not raced.

### 3.2 Root LP evaluation

Propagate and solve in a loop, recording reduced costs; tightens pair members by reduced cost against the cutoff, and runs the root probe once a cutoff exists.

Reduced-cost tightening is `bilevel_reduced_cost_tightening` (bit 1 at the root, bit 2 in the tree).

### 3.3 Root probe (once a cutoff exists, while the tree is empty)

Tests pair sides against the cutoff and fixes refuted sides globally. It fires again after every incumbent improvement until branching starts.

Each firing is admitted against a 5 s budget. Along the way it harvests a lower bound from improving solutions, turns dual proofs into a one-shot global propagation, and records leverage and pseudocost seeds for pair branching.

At `-j 2` and above the pass fans out over all threads (`bilevel_parallel_root_probe`).

1. **Propagation sweep.** Both sides of every pair, no LP. It collects the free refutations and their cascades first.
2. **Reduced-cost fixing** from the duals of each side optimum, which refutes a side without another LP.
3. **LP-backed probes.** Force a side and warm re-solve under the cutoff with an iteration cap; a crossing proves the other side globally.

### 3.4 λ overlay (`bilevel_root_dual_overlay`, after a long root LP)

A small cleanup LP re-derives canonical duals at the root point. A complementarity-feasible result is offered as an incumbent.

It runs only when the root LP took at least 4 effort-seconds, and again when the root is done if no incumbent exists by then.

### 3.5 Root heuristic pass

The bilevel engines run as one pass under a soft budget, ordered by how strongly leader and follower are coupled. Every candidate is re-certified by the MIP solver.

The presolved boxes are first mapped back onto the original columns, so the engines build their LPs from bounds presolve has tightened. Only bounds that constraints forced count as pins. If an incumbent already sits at the root bound, the pass stops.

**DVS** (dual-vertex search) picks a vertex of the follower's dual polyhedron, which does not depend on the leader. Its support says which pairs are dual-active, so pinning the complementarity pattern turns the KKT model into a plain LP whose every feasible point is bilevel feasible. DVS walks the simplex-pivot neighbours of that vertex, each a warm pinned LP. A pivot changes two pairs in a coordinated way, which is exactly the move single pair flips cannot express.

**PADM** splits the KKT model into a primal and a dual block, solves them alternately, and penalizes their coupling until the complementarity gap closes.

1. **PADM lanes start** at `-j 2` and above: one lane at `-j 2`, two from `-j 3`, cold PADM runs beside the chain (`bilevel_padm_lanes`).
2. **User heuristics,** first slot.
3. **Greedy follower response.** Fix x, solve the true follower LP: bilevel feasible by construction, and its duals complete the KKT point. Skipped above the coupling threshold where PADM dominates. Each candidate is polished, and the polished point seeds PADM. If the completion misses the root bound and the model has leader/follower twins, a second completion runs from the leader-lifted root point before the polish ([heuristics.md](heuristics.md), "Leader-lifted second seed").
4. **DVS from the root LP point,** where greedy does not open the chain. After an expensive root LP it is skipped and DVS in feasibility mode runs early instead. If these runs miss the root bound, they run again from the leader-lifted root point.
5. **PADM** from the root LP point.
6. **Alternate seed.** Greedy, then PADM, from the optimum of the plain LP, the presolved model without the strong-duality rows (`bilevel_plain_optimum_seed`), so a second starting basin, independent of which optimal vertex the root LP returned, gets its own pass. It exists only where an aggregated row was appended and moved the root vertex.
7. **User heuristics,** last slot.
8. **Lanes joined.**
9. **Seeded DVS** from the best point so far, plus a chained DVS from the best lane point. Skipped on large presolved models.
10. **Best candidate injected.**

### 3.6 Root restart check (models with integer columns)

The stock restart fires when at least 10 % of the integer columns have become inactive. Under `-r lp-lp` only a model with the exact strong-duality rows of an implied-binary leader has integer columns (its binarized linking variables); pure-pair models never restart from the root. Under `-r mip-lp` the leader's integer columns count as well.

### 3.7 Separation rounds

Complementarity intersection cuts, round by round, until the bound stops moving.

A round propagates, re-solves the LP, propagates reduced costs, runs the separators, and re-evaluates the root (which may probe). While no incumbent exists, the heuristic hook then fires on the re-solved point.

The loop ends when a round finds no cut, finds only template rows, after five rounds without bound movement, or at the round limit: 2√(log₂ of the maximum tree size), which is 2√k for a pure-pair model with k pairs. The generic separators (tableau, path aggregation, mod-k, implied bounds, cliques) are not registered on models with pairs, except in the main MIP of a model with the exact strong-duality rows of 1.6, where they run next to the complementarity cuts; its sub-MIPs run without them.

1. **Intersection cuts** on violated pairs, at most 30 per call (`-C root`, the default).
2. **Capacity-bound cuts** on the exact strong-duality path, inert until an incumbent exists.

These cuts and the strong-duality root rows are rounded so that each row stays valid: the right-hand side is summed in double-double and rounded once, on the side that keeps the row valid, and the rounding residual of each coefficient is paid over the column box, or the coefficient is rounded toward the weaker row. A row whose residual no bound can pay is not built.

### 3.8 Complementarity RINS (`bilevel_clns`, once an incumbent exists)

Pins every pair that the incumbent and the root LP point decide the same way, and searches the remaining pair tree with the full branch-and-bound machinery. The LP point is the root LP optimum before the separation rounds, also at the root of a restart: the intersection cuts cut that vertex off, and the re-solved point agrees with the incumbent on fewer pairs. The search LP keeps the cuts.

A ladder retries an exhaustively searched neighbourhood with the least confident pins dropped.

An incumbent found since the last root LP evaluation (the ladder's, or a rounding or shifting point, or a user-callback solution) can lower the cutoff so far that propagation leaves the global domain infeasible: no better point exists. The stock root heuristics that copy the global domain then return at once, as root reduced-cost fixing does since #459, and the next root LP evaluation ends the root.

### 3.9 Root done

If there is still no incumbent: the λ overlay again, a second heuristic pass from the cut-strengthened point, then DVS in feasibility mode once (at most 30 s).

On a model with integer columns a last restart check follows. Then the root is queued and branching starts.

## 4. Tree search

The serial tree picks nodes by best estimate, with a best-bound pick every tenth node, and plunges up to 100 nodes deep. Row bounds are first-class, backtrackable domain changes, so pinning a row active is undone on backtrack like any variable bound. Each node runs these steps:

### 4.1 Propagation

Stock bound propagation plus the pair rules, to a fixpoint.

The rules are bits of `bilevel_compl_propagation`. The default, 5, enables two: a positive primal side forces the dual to zero, and a positive dual pins its row active. The rule that a positive row slack forces λ to zero is off by default.

### 4.2 Node LP

The node relaxation solves the node; by default that is the joint LP, warm re-solved from the parent's basis.

The relaxation is pluggable (`bilevel_node_relaxation`). With a weaker relaxation, the search completes λ before claiming a leaf and recovers a stuck node with a temporary joint LP.

### 4.3 λ probing with pins (`bilevel_lambda_probing`, main search only)

For each pair the node LP violates, set λ<sub>i</sub> ≤ 0, propagate, undo. A refuted child pins the primal side for this node, and the whole node is evaluated again.

If propagation proves λ<sub>i</sub> ≤ 0 infeasible, every point of the node has λ<sub>i</sub> > 0, so complementarity forces the primal side. The cascade lives in the dual block (stationarity rows, dual boxes, strong-duality rows), which is the part a degenerate LP vertex says least about, so propagation refutes children the LP cannot see.

Pins are optional, which makes every cost control safe: a pair with λ<sub>i</sub> = 0 at the LP point is never probed, a cheap check runs first, and a shallow round goes deep only while refutations pay against LP work. All gates count deterministic work. A domain the pins leave infeasible is pruned as bound-exceeding.

### 4.4 Leaf test (no fractional integers)

Completes λ if needed and tests complementarity; an accepted point becomes the incumbent after a re-check in the original space.

A rejected point gets one re-solve at a 1000× tighter tolerance, then the node branches on the pairs it violated. A node closes only if its point attains the node bound.

Under `-r mip-lp`, before any candidate point is offered, from a leaf or from any heuristic, the candidate one-opt (`bilevel_candidate_one_opt`) moves each integer column with an objective cost that no pair holds and that is in no row of a row pair towards its cheaper bound, as far as its rows and bounds allow. The moved point keeps the follower's problem and every pair; when the acceptance rejects it, the point as given is offered after it ([heuristics.md](heuristics.md)).

### 4.5 Reduced-cost reduction and pruning

Reduced costs against the cutoff tighten the domain; any change re-evaluates the node. A node whose LP is infeasible or above the cutoff is pruned.

### 4.6 Node heuristics (every 50th open node)

The heuristic hook fires node PADM, plus any user node heuristics, on the node LP point.

It starts after a 5 s warm-up, draws on a pool of 5 % of the time limit, and backs off by doubling the interval (up to 64×) while it finds nothing. Greedy and rounding run at the root only.

In the parallel tree the cadence counts the open nodes of all workers. The workers defer their node points, and the main thread replays the newest ones at the next sync ([heuristics.md](heuristics.md), [parallel_tree_search.md](parallel_tree_search.md)).

**Guessed-cutoff sub-MIP** (`bilevel_guessed_cutoff_submip`, pair models with integer columns, main MIP). Checked once per plunge, outside the pool above: it first runs once the solve's LP iterations outside heuristics reach 50 000, then each time they reach four times the work at its previous call. It solves the whole model as a sub-MIP under a guessed objective bound halfway between the lower end and the cutoff. The lower end is the dual bound, or the guess of the last call that ended Infeasible when that guess lies between the dual bound and the cutoff, so a refuted guess is not repeated. Each call may spend a tenth of the work so far, divided by four for each call in a row that found nothing. Nothing the sub-MIP learns under the guess leaves it except a feasible point; a point that closes a quarter of the gap asks for one restart (4.9). At `-j 2` and above only worker 0 calls it, and the tree's stop flag ends a running call ([heuristics.md](heuristics.md)).

### 4.7 Branching

Fractional integer columns first, with the stock rules. Otherwise one complementarity pair is split into a primal child and a dual child.

The dual columns carry zero cost and are held only by stationarity rows, so the λ values at an LP vertex are pivot-order luck; scoring pairs off them would score off noise. That is why a cleanup LP picks a canonical λ before scoring.

Conflict analysis and symmetry handling are off for models with pairs, row-pin branches record no pseudocosts, and dual proofs under row pins are never stored globally.

1. **Branching point.** Decided once per solve by default: the node LP point or the face-canonical point (`bilevel_complementarity_branching_point`).
2. **λ-cleanup.** A small LP finds the λ of minimum complementarity gap at the node solution (`bilevel_dual_cleanup`). If that system is empty, the node is pruned as bound-exceeding. If the cleaned λ resolves every pair, the node point with it is offered as an incumbent.
3. **Candidates.** Pairs violated on both parts, min(|s|, |λ|) above the feasibility tolerance; pairs a rejected leaf violated; and pairs the LP satisfies but whose split unlocks a large propagation cascade (`bilevel_leverage_branching`), offered only when some violated pair exists.
4. **Pick.** Max-product |s| · |λ| by default (`-b`: pseudocost, probe and max-min violation are the alternatives), with a safety net back to max-product.
5. **Children.** The primal side first: pin the row active, or the variable at its bound. The dual side, λ := 0, opens on backtrack.

### 4.8 Node separation

At the first node of each plunge, a separation round over the cut pools. Complementarity cuts at nodes are off by default (`-C node` or `-C both` turns them on).

A cut-usefulness detector watches these rounds and stops them once they no longer lift the bound often enough (`bilevel_cut_use_detector`).

### 4.9 Pair restart

Once the incumbent has improved by a quarter of the gap the tree started with, the solve restarts: presolve and the whole root run again with the new incumbent.

At most twice per solve, and not once half of the tree has been pruned (`bilevel_pair_restarts`). The stock restart triggers stay off on pure-pair models.

On pair models with integer columns (`-r mip-lp`, or `-r lp-lp` with the exact strong-duality rows of 1.6) the stock triggers stay on, and the incumbent trigger also fires there, while under a tenth of the tree has been pruned (`bilevel_mixed_pair_restarts`), in the serial tree and in the parallel tree (4.10). The point of a guessed-cutoff sub-MIP call (4.6) that closes a quarter of the gap at its call asks for one restart of its own, on the same terms.

Once a rebuild has come back unchanged, both restarts go ahead only when the better incumbent's cutoff decides something: a tenth of the open pairs resolved, in the global domain or by one complementarity probe pass under the cutoff, or a tenth of the integer columns fixed, or the global domain moved past the model's bounds on a tenth of the columns. Otherwise the tree stays and keeps the pass's column decisions, and a pass that proves the incumbent optimal ends the solve ([restart_policy.md](restart_policy.md)).

### 4.10 Parallel tree (`-j 2` and above)

The search runs exactly as at `-j 1` until the queue holds 8 open nodes per thread, then hands over to one asynchronous worker per thread.

Each worker has its own queue; every tenth refill takes the best-bound node across all queues, and an idle worker steals from the fullest. The incumbent value is shared without locks. Workers pause on a new solution or every 5 s to synchronise solutions, cut pools and domains.

The parallel tree is not deterministic. The incumbent restart of a pure-pair model (4.9) does not fire in it; the stock huge-tree restart does, and on a model with integer columns the incumbent trigger and the guessed-cutoff restart are checked in the single-worker pre-phase and at each pause ([restart_policy.md](restart_policy.md)). A model whose presolved form has no pairs runs the stock parallel loop instead, which keeps its restarts. The exact strong-duality rows keep the pairs, so a bilevel model gets there only when the presolve resolves every pair and integer columns remain; no instance of the collection does.

## 5. Finish

### 5.1 Original-space check

The incumbent is mapped back through presolve and complementarity is checked again in the original space. A point that fails is never reported as a solution.

The check fails closed: a violating incumbent turns the result into a solve error, even under a limit status, and a candidate that was never accepted is withheld.

### 5.2 Report and exit code

Prints the solving report and exits with a code that says what happened: 0 optimal, 2 infeasible, 3 time limit, 4 numerical trouble or solve error, 7 memory limit, 8 node or solution limit (`mip_max_nodes`, `mip_max_leaves`, `mip_max_improving_sols`, `mip_max_stall_nodes`; on a model that solves as a plain LP also `simplex_iteration_limit` and `objective_bound`), 9 objective target reached (`objective_target`), 10 unbounded relaxation (the relaxation with complementarity and integrality relaxed has a ray; the bilevel problem is not decided), 11 unbounded (a model that solves as a plain LP, lower level resolved by presolve and no integer columns, has a ray: that LP is the whole problem, so the problem is proven unbounded), 1 no result. A HiGHS "infeasible or unbounded" verdict is decided before the report by solving the relaxation once more without presolve; it is called infeasible only with an infeasibility proof and unbounded only with an unbounded direction from a feasible point; anything else stays undecided, code 4 (`HighsMipSolver::decideUnboundedOrInfeasible`): infeasible gives 2, unbounded 10. On the plain-LP path HiGHS settles the verdict itself by solving the LP once more without presolve: infeasible gives 2, unbounded 11.

The time limit is wall clock for the whole run; the MIP solver gets it minus the preparation time. The memory stop triggers on `--memory-limit` or when free memory runs low.

## Further reading

| Topic | Document |
|---|---|
| Every option, its default and its evidence | [solver_options.md](solver_options.md) |
| Follower presolve rules | [ll_presolve_spec.md](ll_presolve_spec.md) |
| Strong-duality rows | [sd_architecture.md](sd_architecture.md) |
| Primal heuristics (PADM, greedy, DVS, user heuristics) | [heuristics.md](heuristics.md) |
| Intersection cuts | [intersection_cuts.md](intersection_cuts.md) |
| Pair branching rules | [branching_policies.md](branching_policies.md) |
| λ probing with pins | [lambda_probe_propagation.md](lambda_probe_propagation.md) |
| Node relaxation interface | [node_relaxation.md](node_relaxation.md) |
| Beers LP, the simplex solver | [beers_lp.md](beers_lp.md) |
| Restarts | [restart_policy.md](restart_policy.md) |
| Parallel tree search | [parallel_tree_search.md](parallel_tree_search.md) |
| Determinism and work budgets | [determinism.md](determinism.md) |
| Ideas measured and dropped | [measured_negatives.md](measured_negatives.md) |
