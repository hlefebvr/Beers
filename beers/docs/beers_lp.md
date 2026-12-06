# Beers LP: adapter design and contract

Beers LP is a sparse bounded dual simplex of our own. Its routes
(`BeersLpRoutes`) answer the warm LPs of the bilevel KKT workload: the pair
tree's node LPs and their separation re-solves, the root LP's re-solves
after its first solve, the root complementarity probe, the λ-cleanup and
face auxiliary LPs, and the hinted classes of the controls below. They
live behind an LP's solver object, inside the engine implementation of its
simplex solver (`BeersSimplex`, [simplex_interface.md, Routes at the
seam](simplex_interface.md#routes-at-the-seam)): an LP that carries routed
hints is a solver object with the routes' class, solved through the
per-solve recipe `BeersObjectLp`, and every request of it goes through
`Highs::resolve`, where the routes see it first. What they do not take, and every solve of every other solver object
of the run (the simplex clean-up after an interior point solve, the solves
inside the object's presolve flow, sub-MIPs, auxiliary objects), is
answered by the engine as the object's own simplex solver, or left
unanswered; no solve enters the built-in simplex. The engine is the
default simplex solver (`bilevel_simplex_solver=beers-lp`;
`bilevel_simplex_solver=highs` builds every LP without a class and the
built-in simplex in every object). Until 2026-11-25 the routes sat in a
composite LP backend (`BeersLpBackend`) over the HiGHS adapter of the
former LP interface (both deleted; every LP is now a solver object of its
own); this document's
"solver object" or "solver object's own solve" is the object's own solve, and
"the composite" in the history below names those routes. The routes
block's row `engine simplex in solver objects` counts the object's own
engine solves.

Whole-solver effect, last accepted campaign `f90c65149` (300 s, `-j 1`;
record in [beers_lp_completion.md, section 6](internal/beers_lp_completion.md#6-campaign-record)):
HiGHS simplex / Beers LP total 1.214 espresso (155 instances), 1.277 lungo (264);
B&B 1.202 / 1.252; solved 140 / 155 and 244 / 264; 0 wrong results. The
later rounds kept every tree of their identity panels, except that the
smaller tallied objects of the squashed PR #49 review fixes move
memory-bound runs (ic97 seed 0); the adapter and engine structure refactor
is bitwise the review fixes' tree on 60 cells and cost a measured 0.9 % B&B
(36 cell-seeds, geomean 1.0088, no cell worse than 1.03), which the timing
recovery round (2026-11-13) recovered bitwise (B&B 0.991 against the
structure refactor's tree on the same panel, every
tree identical) with two call-path levers: the `-Bsymbolic-functions` link
of `libhighs` and the forced-inline loop steps of `DualSimplex::iterate`
(platform notes in section 10; engine side in
[beers_lp_design.md, section 13](beers_lp_design.md#13-files)).

Where the rest lives:

| topic | document |
|---|---|
| engine contract: result statuses, LP form, minor LU, epochs, the dual iteration, shifts, phase 1, certificates, edits, checkpoints, engine files | [beers_lp_design.md](beers_lp_design.md) (cited from the code by section number) |
| neutral surface the routes use (hints, route tag, hinted checkpoints, start tags, retained bytes) | [simplex_interface.md](simplex_interface.md#object-methods) |
| every knob with its default, its contract and its evidence | [solver_options.md](solver_options.md#node-lp-engine-beers_lp_) |
| every rejected idea with its numbers | [measured_negatives.md](measured_negatives.md) |
| the audit plan's status and the campaign record | [beers_lp_completion.md](internal/beers_lp_completion.md) |

This document is the adapter's design and contract, the reasons for the
engine's design choices, and the invariants with the tests that pin them.
A measured fact that justifies a choice is stated once, with its number and
the round (R*n*), milestone (M*n*), audit step (A*n*) or campaign that
produced it. The round reports and run logs are kept with the evaluation
repository and are not part of this repository.

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

## 1. Architecture

### 1.1 Layers

```
MIP / bilevel layer      HighsLpRelaxation, HighsLambdaCleanup, face lane, probe,
        |                auxiliary and PADM block LPs
        |  request hints, LpSolveResult::route, retained iterate,
        |  keepStart / releaseStart / preferStart, retainedBytes, deferred duals
BeersObjectLp            the per-solve recipe: the request in a BeersSimplexRequest
        |                (start, method, limits, work stop, set-up call)
Highs (solver object)    Highs::resolve, edits, basis, services
        |
BeersSimplex             the engine implementation of the object's simplex solver
   |-- Host                BeersLpRouteHost over the object: views, defaults,
   |                       the basis store, the LP presolve service, the clock
   `-- BeersLpRoutes       routing, edit forwarding, the answer
         |-- BeersLpRoute          node route (pair tree, separation, probe)
         |     |-- BeersLpStartStore   checkpoint cache, kept starts, memory tally
         |     `-- BeersLpNodeState    one engine state as the routes hold it
         `-- BeersLpCleanupLane    cleanup lane (λ-cleanup and face LPs)
        |
Beers LP (beers/lp)      Engine / Workspace, DualSimplex, BasisFactor, ...
```

Rules of the layering:

- The engine (`beers/lp/`, namespace `beers::lp`) reads and writes
  only the neutral types of `LpSolverTypes.h`. It carries no native-solver
  name in code, comments or its design document.
- The routes (`lp_iface/BeersLpRoutes.{h,cpp}` and their private units)
  name no HiGHS type, function or option: they read the object's model
  through the zero-copy views of their host, its tolerances, limits and
  add-time drop threshold through `solveDefaults()`, and book the engine's
  charge on the caller's clock through the host (`chargeEngine`: the
  object LP's `effort()` is the object's work counters, the engine's answers
  included). The host (`BeersSimplex::Host`) is the only place that
  translates. The object LP's set-up sets their class where the option
  `bilevel_simplex_solver` is `beers-lp` (the default; `--simplex highs`
  selects the built-in HiGHS simplex instead).
- The routes do not have the object repair a basis their
  engine state produced. Such a basis (`engineBasisForStandard`: the
  carried basis after a column or coefficient event, the postsolved basis
  of the cold route, a pending engine's statuses) goes over as statuses
  with exactly `num_row` basic variables, marked exact: the first
  `num_row` basic variables in column-then-row order stay basic, the rest
  become `kNonbasic`, and a basis short of basic variables takes the first
  nonbasic logicals in row order (the engine's own rule when it installs a
  basis). A singular one is repaired by the engine's factor when the next
  engine solve installs it (dependent columns replaced by the logicals of
  the dependent rows), or by the solver object's own solve at its own solve; the
  solver object's own repair at `setBasis` (an LU of the basic columns
  that replaces dependent ones by logicals) is not run on it. A caller's
  basis with `exact = false` (a restart's root basis, the dual vertex
  search's pivot basis) is still repaired by the solver object, as on
  its own: at `setBasis` the routes cannot tell whether the next solve
  is theirs, and routes that take nothing must behave as the object alone
  (`beers_plain_mip_identity`). Unit case
  `singularBasisToEngine` in `beers-test-lp-node-lp`.
- The solver object needs the engine for nothing; the engine needs the
  solver object for the queries it does not serve and the
  bounds and basis it reads through the views (it starts from the standard
  basis, or from the slack basis without one, but needs no standard solve
  to start).
- Callers reach it only through hints and the neutral route surface; no
  caller downcasts to start, inspect or release it. The probe pass's
  checkpoint policy and the per-context hint selection live in
  `HighsLpRelaxation`, expressed on that surface, so on a backend without a
  route they reduce to the native warm chain.
- `BeersLpRoutes.h` holds the route and the lane behind
  `std::unique_ptr<BeersLpRoute>` / `std::unique_ptr<BeersLpCleanupLane>` and
  includes no engine header. `BeersObjectLp` knows nothing of the engine;
  it reaches the routes through the object's methods only
  (`BeersSimplex::routes()` serves tests and diagnostics).

### 1.2 Files and classes

Engine units: [beers_lp_design.md, section 13](beers_lp_design.md#13-files).
Route units (`beers/lp_iface/`; all but `BeersLpRoutes.h` private to
`BeersLpRoutes`):

| file | contents |
|---|---|
| `BeersSimplex.{h,cpp}` | the engine implementation of the simplex solver: the routes' host over the solver object, the hooks that feed the routes' edits, the basis store, the answer views and the object methods ([simplex_interface.md](simplex_interface.md#routes-at-the-seam)) |
| `BeersLpRoutes.{h,cpp}` | `BeersLpRoutes` and `BeersLpRouteHost`: the engine-state side of every query and edit, the three-lane `solve` (cleanup lane, node route, not taken), the answer and its views |
| `BeersLpRoute.{h,cpp}` | `BeersLpRoutes::BeersLpRoute`: live and saved states, the workspace, edit log and edit history, `trySolve` / `afterNative` / `restore`, the engine's own starts, the parent start, the effort charge, row events; `BeersLpNodeStats` (report counters); `BeersLpAdapterConfig` (the routes' knobs, parsed once per process) |
| `BeersLpRoutesReport.cpp` | `BeersLpRoutes::reportRoutes()`: the `BEERS_LP_NODE_*` lines (section 6), table-driven, once per solver object |
| `LpRouteTally.{h,cpp}` | the process-wide route tally of the solving report (section 6) |
| `BeersLpNodeState.h` | `BeersLpNodeState`: one engine state (status mapping, basis tags, exports, the cached status hash and the edit-log epoch; accessor `engine()`); `LpStatusHash`, `lpBasisStatusHash` (the one status hash) |
| `BeersLpStartStore.{h,cpp}` | `BeersLpStartStore`: the checkpoint cache, the kept starts, the honest tally and the memory check, its `Stats` |
| `BeersLpCleanupLane.{h,cpp}` | `BeersLpCleanupLane` and `BeersLpCleanupStats` |
| `BeersLpEditLog.h` | `DirtySet` (the edit log of both lanes), `WorkMeter` (charged work per solve), `kLpStatusCount` |

MIP-side units that drive the routes: `HighsLpRelaxation` (`setBeersLp*Context`,
`beersLpProbe*`, the face lane `FaceLaneEnv`),
`HighsMipSolverData::probePass` (rebase policy, `ProbeEnvConfig`),
`HighsSearch` / `HighsNodeQueue` (`LpStartTag` per open node),
`HighsLambdaCleanup` and `HighsLambdaCleanupTrace` (the cleanup trace for
`beers-lp-cleanup-replay`).

Configuration: `beers::lp::Config` (`lp/Config.h`) holds the engine's 70
settings with their defaults; `Config::defaults()` parses the `BEERS_LP_*`
overrides once per process (`Env` snapshot) and every `DualSimplex`
copies it at construction (`DualSimplex::config()`), so no engine reads the
environment afterwards and the lanes and tests edit their engine's copy.
`BeersLpAdapterConfig::get()` does the same for the adapter's knobs. The
environment must be set before the first backend is built.

### 1.3 Routes and selection

The MIP layer marks each solve with a hint; the adapter decides whether the
engine answers.

| solve | hint | switch | default |
|---|---|---|---|
| pair-tree node LPs (continuous complementarity model, main tree) | `kLpHintBilevelPairTree` | `bilevel_simplex_solver` (shorthand `--simplex`) | Beers LP over `highs` |
| node separation and cut-aging re-solves under the tree route | tree hint | with the node route | on |
| root LP solves of a pure-pair model from a basis (separation rounds, cut aging, bound tightening, the first solve after a model load from a basis) | `kLpHintBilevelRoot` + pair-tree hint | with the node route | on |
| the same root re-solves of a model with integer columns or without pairs and of every sub-MIP | `kLpHintBilevelRoot` + `kLpHintMipTree` | with the node route | on |
| the main MIP's root LP without a basis: its first solve after a model load (and after a restart's reload), with LP presolve | `kLpHintColdStart` + the hint of the model's tree nodes | `bilevel_node_lp_cold_solves` | on |
| node LPs of trees with integer columns or without pairs and of sub-MIP trees, their separation / aging / conflict re-solves and strong-branching trials | `kLpHintMipTree` (trials: + `kLpHintTrial`) | with the node route | on |
| node LPs of heuristic searches on LP copies (the complementarity neighbourhood search CLNS, the dives of the stock neighbourhood heuristics), their conflict re-solves and the aging re-solve of RENS / RINS on the copy, with their work deadline | `kLpHintDive` + the hint of the model's tree nodes | with the node route | on |
| the auxiliary LPs of the dual vertex search, the completion and the polish heuristic, and the LP of the stock rounding heuristics: every solve | `kLpHintAuxiliary` | with the node route | on |
| the repair LP of a new integer-feasible point: every solve but the first uncapped one (warm re-solves, capped cold redos) | `kLpHintAuxiliary` | with the node route | on |
| the continuous linear block LPs of the PADM heuristic: every solve | `kLpHintAuxiliary` | `bilevel_node_lp_padm_blocks` | on |
| root complementarity probe, every solve of the probe LP after the pass's first | `kLpHintComplProbe` (+ pair-tree hint on a pure-pair model) | with the node route | on |
| probe pre-sniff copy and parallel side workers | `kLpHintComplProbe` | with the node route | on |
| λ-cleanup LP | `kLpHintBilevelCleanup` | with the node route | on |
| face LP of the `face` / `auto` branching-point strategy | `kLpHintBilevelCleanup` + `kLpHintFaceLp` | with the node route | on |

- The routes exist only where the engine is selected
  (`bilevel_simplex_solver=beers-lp`, solver_options.md): on the LPs that
  carry routed hints (relaxation and its copies, face LP, λ-cleanup LPs).
  Every route is on with the engine; the two routes with a control of
  their own, the cold route (`bilevel_node_lp_cold_solves`) and the PADM
  block route (`bilevel_node_lp_padm_blocks`), are solver options (feature
  controls): `on` / `off`, set with `-o`, an options file or the C++ API,
  read from the options of the model the LP serves, and inert with
  `bilevel_simplex_solver=highs`. The other routes had controls of their
  own during the engine's rollout; they were removed on 2026-11-30, when
  their off side had become the engine without routes.
- The probe-route rules ask the LP's backend first (`routesHints`):
  without the routes the route and its mechanics are off without any
  environment setting.
- Integer-branching trees, sub-MIP trees and their strong branching have
  a route again (section 4.2, integer-tree route); an earlier one was measured neutral at campaign scale (campaign
  `64a9de5ec`: within 1 % on both families) against the tuned HiGHS LP
  solver and removed. Heuristic dives and the neighbourhood search have a
  route (section 4.2, dive route). The root re-solves have a route again
  (section 4.2); an earlier one, measured against the tuned solver (root
  seconds geomean 1.002), was removed in October 2026.
- Two prototype engines (a dense tableau and a LAPACK-anchored revised
  simplex) were measured slower than this engine and removed (solver_options'
  Removed options).
- `kLpHintNoQualityMeasures` lets a lane skip its O(n + m) infeasibility
  measures (bitwise).

**Engine versus search policy.** Relative to `feat/bilevel-landing` the
branch changes two search-policy rules, the probe's decision-value gate and
its converged-miss cap-out, both on the engine route only. The inventory of
both classes and the evidence are in
[solver_options.md](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23).
An engine-only comparison is the default with and without
`bilevel_simplex_solver=highs` (the two probe-route rules are inert with the
HiGHS simplex).

## 2. Algorithm: what the engine does and why

The mechanisms are specified in [beers_lp_design.md](beers_lp_design.md);
this section gives the choice behind each and the number that decided it.

### 2.1 Dual simplex with steepest edge

- Bounded dual simplex over `[A_S, -I_L]`, exact dual steepest edge (DSE)
  weights with a tau FTRAN per iteration on the node, probe and face
  engines; a cold install seeds exact weights at every size (exact seeds
  paid at every measured size) and restores carry them by variable
  (engine section 6).
- The cleanup lane runs the approximate update (no tau FTRAN) on its warm
  solves. Its
  iterations are cheap (2-3.5 us on 26-89-row LPs, 2026-10-25) and a dual pivot
  there is mostly fixed sparse-machinery cost: 5.4k cycles at m = 26. Its
  cold solves and the rest of a warm solve that turns out long run the
  exact update (`Request::exactWeightsAfter`, section 4.3): over many
  pivots the approximate weights lose the edge norms and the solve takes a
  multiple of the exact rule's iterations.
- PRICE takes the ascending row-wise pass in the column-wise regime when it
  costs less than 0.7 of the column pass (bitwise).
- The dense-A passes (row-wise reduced costs, the eligible-partition diff,
  the verification estimate) run only when nnz(A) >= 32 (n + m)
  (`Config::denseRatio`); on sparse LPs their gain is small and their order
  moves pivot paths.
- **Singleton crash of an LP without costs** (`singletonCrash`): a dual
  start from the slack basis on an LP whose structurals all have zero cost
  (a pure feasibility problem: every basis is dual feasible with y = 0,
  every dual ratio ties at zero) first makes, in every row the slack basis
  leaves infeasible, a single-entry structural basic in place of the
  row's logical, at the value that puts the row at its violated bound
  (the one of largest |a| whose value lies within its bounds). The column
  has zero cost, so y and every reduced cost stay those of the slack
  basis; the dual simplex would make the same pivots one by one at zero
  steps. s250r10_0_100's dual selection LP of the completion (reduced
  129250 x 136737, 129135 single-entry columns, 116644 rows infeasible at
  slack): 112776 swaps, then 13055 iterations, 18 s, against 610891
  iterations, 873 s without the crash (the standard dual simplex behind
  its presolve 121732, 67 s; 2026-11-24). An LP with a cost keeps the
  slack start.

### 2.2 Ratio test: Harris with bound flipping

- Harris two-pass with bound flipping (BFRT); the Harris tolerance ramps
  0.5 -> 0.99 tolD over the first 100 updates after a refactor; within the
  last group the largest |alpha| wins with a seeded tie-break
  (`Config::tieBreak`).
- On LPs with at least 20000 rows (`Config::tiePinnedMinRows`) the tie-break
  takes the fewest column entries within 10 % of the largest |alpha|
  (`tieBreakLarge` 2), and the tie ladder is skipped in an
  iteration whose step is pinned at zero by at most 32 free columns
  (`tiePinnedGate`, `tiePinnedMaxFree`; 2026-10-21); smaller LPs whose warm
  solves need the ladder lose with the gate.
- Tie ladder: after 3 zero dual steps (`perturbAfterDegenerate`) tied candidates
  get cost shifts of 100 tolD (30 on LPs past the perturbation size gate,
  `perturbScaleLarge`); no ladder in a solve that took the entry
  perturbation with at least 10 primal infeasibilities at entry
  (`tiePerturbedMinInfeas`).
- The 2026-10-21 tie-ladder and dense-path variants are in
  [measured negatives](measured_negatives.md).

### 2.3 Entry perturbation, cost shifts and primal cleanup

- **Entry perturbation** (engine section 7): warm solves that enter with
  primal infeasibility perturb the zero-cost structurals (the KKT dual
  block) by Koberstein (2005, section 6.3.1, steps 1, 2 and 4), towards the
  finite lower bound. The full entry perturbation is what keeps the pair
  trees small: the lazy, nonbasic-only and infeasibility-gated forms grow
  them (12-instance panel B&B 1.10-1.36, general30 / lseu / ic97 nodes
  1.3-4x, 2026-10-23). Against the removed native-derived recipe (14 instances x
  5 seeds, A3) the shipped form is B&B 1.056, Koberstein's published sign
  with his density weights 1.316, the shipped sign with density weights
  1.128.
- **Sign on costed boxed columns**: a boxed column with a negative cost
  is perturbed towards its upper bound (-1), every other column keeps +1
  when its lower bound is finite. It concerns costed columns only
  (standalone engines, `perturbCosted` solves). trento1_0_100 `-r mip-lp`
  root: 393-409 fractional integer columns with the lower-bound sign,
  0-5 with this one (seeds 0-3); ic97_potential_0_100 `-r lp-lp` solves
  11 of 12 seeds within 300 s with it against 7 of 12 without, at 0.59x
  the synthetic ticks (2026-11-24; seeds 0-3 alone had shown it slower at
  2 of 4, the pure-pair tree lottery).
- **Seed**: the run's `random_seed` (`--seed`, through `LpSettings` /
  `LpSolveDefaults`) salts the perturbation's magnitudes, the ratio test's
  tie-break and the engine's random draws (repair margin, tie ladder, stall
  perturbation) on every engine the adapter builds (node-route workspace,
  cold route, cleanup lane). Seed 0 keeps the fixed sequences, so a seed
  panel samples the engine's vertex choice as it samples the native
  solver's.
- **Size gate**: no entry perturbation on LPs with at least 5000 rows
  (`BEERS_LP_PERTURB_MAX_ROWS`): node solves 33-45 % faster on sp97ar /
  sp98ic / h80x6320d, panels B&B 0.945-0.969, neos-686190 0.626 on 5 / 5
  seeds; the loss is cmflsp50 (nodes 0.673, gap 0.314 -> 0.308 %) (2026-10-25).
- **Free-column rule**: an LP whose free structurals are at least 2.5 % of
  its columns and at least 100 is unperturbed from the load on
  (`perturbFreeShare`, `perturbFreeMin`; 2026-10-19). The per-solve form of the rule
  moved trees and is not used.
- Not on cold solves (restores by refactor or exchange): it doubled the
  cold-restore iterations without changing node counts. The cleanup lane
  perturbs only LPs with at least 1000 rows (`kLanePerturbRows`, on warm and
  cold solves;
  replay: +5-10 % us per call below, 2026-10-20).
- Wrong signs the perturbation creates are repaired by cost shifts only,
  landing at (1 + u) 0.1 tolD on the feasible side
  (`shiftMarginScale`), never by flipping a boxed column across
  its range (2026-10-19).
- **Shift removal and primal cleanup**: at optimality every shift is
  removed and d updated; remaining dual infeasibilities go to primal phase
  2 (solves with cost edits) or a Dantzig cleanup. Unboxed nonbasics
  wrong-signed beyond 0.01 tolD are repaired (0.001 on LPs with at least
  10000 rows, `unboxedCleanupTolLarge`); boxed wrong signs with an
  objective impact above 1e-9 are flipped at every Optimal exit (the exit
  scan). The Dantzig cleanup has no anti-degeneracy measure: after 50 zero
  steps in a row it hands the reached basis to primal phase 2, whose
  bound perturbation ends the stall (neos-4387871-tavua_0_100 `-r lp-lp`:
  a node LP's cleanup reached the optimum's objective within 100 pivots and
  then circled the degenerate vertex to the 10k iteration limit, which sent
  the node LP to the interior point recovery; 2026-11-24).
- **Primal phase 2**: Devex reference weights, Harris with flips, lazy
  bound perturbation after 3 zero steps (100 tolP, `primalPerturb`),
  exact or approximate DSE following the dual loop's mode. Its kernels run a
  branch-free ratio pass while the sign changes along alpha exceed 0.4 per
  entry (2026-10-31: lane us per call 0.977, air05 / eilB101 B&B 0.983 / 0.984,
  bitwise).
- **Primal phase 1** (`Method::kPrimal` from a primal infeasible state,
  `PrimalPhase1.cpp`): the composite sum of the basics' violations with a
  piecewise-linear ratio test that lets violating basics pass through their
  violated bound; Infeasible only with a ray passing the tolP-relaxed Farkas
  test. No route issues it yet: the cleanup lane's cold primal start uses
  `Method::kPrimalIfFeasible` (phase 2 from a feasible vertex, else dual).
  [beers_lp_design.md 7.1](beers_lp_design.md).
- The node-route cleanup after shift removal costs 18-28 % of B&B on the
  OR 0.50 cells (the 2026-10-31 B&B anatomy); the levers that remove it move
  trees and failed their
  panels (2026-10-31), what fixed it is the start (section 5.2) and the phase-1
  side (2.4).

### 2.4 Dual phase 1

- Mode 3 (adaptive, the only engine mode): wrong signs up to 100 tolD are
  shifted; larger ones run a phase 1 when the EWMA of the primal-cleanup
  iterations of shift-path solves exceeds 16 (after 8 samples, every 16th
  such solve keeps measuring the shift path), and at once when a repair
  pass meets more than 16 large wrong signs: every one the dual loop does
  not pivot into the basis is dual infeasible again after the shift
  removal. A warm re-solve of mushroom-best's PADM block (8581 rows, new
  costs for every column, 5635 primal infeasibilities at entry) shifted
  3200 wrong signs of up to 1.2e3 on the shift path, whose removal left
  2946 dual infeasibilities to the primal cleanup and the solve to two
  stall declines and the recovery chain (58094 iterations, 9.9 s, in the
  node configuration); phase 1 answers it in 3097 iterations, 0.37 s (the
  standard dual simplex from the same basis 3570, 0.58 s; 2026-11-24).
- The phase-1 side is the auxiliary problem (Fourer 1994; Koberstein,
  section 4.2.1, free box F = 1e4, `phase1FreeBound`) by default
  and the artificial box (M = 1000 max|x|) on the pair-tree node workspace
  below 10000 rows (`phase1ArtificialBox`, set by the adapter): there the
  wrong signs reaching a phase 1 are a few unfixed columns, which the box
  finishes in 111 iterations at 58k cycles against 265 at 63k (OR10x500,
  2026-11-01; OR cells B&B 0.908 on top of the start rule then in place, every OR
  cell faster).
  The cleanup lane keeps the auxiliary problem (mod010: same cycles, moved
  tree).
- On LPs with at least 10000 rows (`phase1LargeRows`) every large
  wrong sign runs the auxiliary phase 1 with every free column boxed
  (`phase1FreeBox` 2), and a phase 1 cut by a limit resumes at the
  next warm solve (2026-10-21: capped probe sides never reach the adaptive
  choice).
- Artificial bounds are released before any return and never checkpointed.

### 2.5 Scaling and original-unit checks

- Powers-of-two equilibration (exact), two to four passes, exponents
  clamped to [-30, 30]. A block of dense rows (more than
  max(0.3 x n, 200) entries, at least 8 rows, at most 0.1 of the rows;
  `kDenseRow*` in `LpData.cpp`) is left out of the passes and scaled by its
  largest entry afterwards (a centred exponent put entries of about 1e3
  into most columns, which the LU's threshold pivoting then prefers;
  2026-10-20).
- Tolerances are per variable (tolP / scale_j, tolD x scale_j), so every
  check is the same absolute tolerance in original units; every export is
  in original units, and exports multiply by the inverse scale where 2^-k is
  exact (bitwise the division).

### 2.6 Verification before Optimal

- Incremental after a fully verified Optimal (only what moved is
  re-checked, with row-wise delta updates of the verified reduced costs),
  full after a refactor, recompute, restore or when the dirty work exceeds
  a fraction of a full pass (engine section 9.1).
- Polish: basics outside a bound by more than 0.01 tolP are pivoted out
  (`Config::polishFraction`).
- Fresh x_B and d before Optimal when the measured drift asks for it, after
  64 iterations without fresh values, once a recompute measured primal drift
  above 1e-5 relative, or when the verified objective error exceeds 1e-8
  relative (`freshObjError`). Drift is never a refactor trigger.
- A second failed Optimal verification in one solve switches the solve to
  refined duals (two refinement steps on every fresh y) instead of
  declining with drift; the unchanged verification decides, a third failure
  declines ([design, section 9.1](beers_lp_design.md#91-optimal)). On 92
  dumped node LPs of mine-166-5_0_100 that the pair tree declined with
  drift, a fresh engine declined 27 before and none after, with all 92
  objectives within 2e-14 relative of the native solver's.
- Full reduced-cost passes run row-wise when the rows with y_i != 0 hold at
  most 0.3 of nnz(A) (`rowwiseDualFraction`).
- The O(n + m) scans (exit scan, shift removal, repairs, `dualFeasible`)
  prefilter 64 variables at a time to the wrong-signed candidates (exit scan
  sp98ic 112 -> 20 us, 2026-10-25; bitwise).

### 2.7 Certificates

- **Infeasible**: node lanes, the native solver's absolute rule; the
  λ-cleanup lane, the tolP-relaxed Farkas test (section 4.7).
- **Cutoff**: L(y) of the current duals, every bound relaxed by tolP. A
  check against a finite target takes L(y) of the BTRAN y unrefined and
  refines only when that y has no finite bound (`lagrangianBoundFrom`); a
  failure estimate from the maintained reduced costs skips full checks
  predicted to fail (`cutoffPredictedBelow`). The node-route cutoff-proof
  study (2026-10-31): B&B 0.987, h80x6320d
  0.897, 0 wrong statuses; claims identical, their last bits differ. The
  c^T x screen runs every iteration; failed full checks back off
  geometrically up to 32 iterations (`cutoffBackoffCap`).
- **Unbounded** (primal phase 2 only): a primal feasible point (within
  tolP, fresh, original units) and an unblocked improving ray r (r_q = dir,
  r_B = -dir B^-1 a_q, entries at or below 1e-9 max |B^-1 a_q| dropped),
  checked with exact signs (`ExactSign.h`; `DualSimplex::certifyRay`): every
  structural r_j towards an infinite bound, c^T r < 0, and every row
  activity (A r)_i towards an infinite side of its row (0 on a row bounded
  on both sides). Any sign that cannot be decided, including under
  fast-math, declines. Zero-cost rays whose wrong sign is rounding noise of
  y are exempted within tolD after at most 2 refined recomputes
  (`rayExemptOn`, `maxNoiseRefines`).
  - *Exact* (`Result::proof = exact`): no row residue. A float ray rarely
    meets an equality row exactly, so a ray with residues is refined first:
    the residual a_q - B alpha in exact arithmetic, rounded once and solved
    scaled by a power of two (it is below the solves' drop tolerance), at
    most 2 steps (`refineRayColumn`, `kMaxRayRefines`); a refined ray
    without residue is exact as well.
  - *Tolerance claim, the last resort after the recovery chain*
    (`Result::proof = tolerance`, `recovery = kStandalone`; owner decision
    2026-11-24 on tolerance claims where no exact proof exists, applied to
    Unbounded as to Infeasible). A ray, refined or not, whose every row
    residue s_i (exact sign towards a finite side) satisfies
    |s_i| <= gamma_k sum_j |a_ij r_j|, with k the row's terms on the ray's
    support and gamma_k = k u / (1 - k u) (u = 2^-53; the sum's own
    rounding charged), and whose cost is below -max(1e-9 sum |c_j r_j|,
    tolD_q), is kept with the basis it was found at. Only when every
    attempt of the chain (section 4.6) left the solve Unreliable is that
    basis installed afresh (no dual repair), its point checked feasible
    again, and the solve answered Unbounded with the ray. With
    `Config::toleranceClaim` off, or without `recoverDeclines`, it
    declines as before (`unproven_unbounded`).
  - *What it proves.* Structural signs and the cost sign are exact, so
    the only defect is the rows' residues. Moving each residue onto its
    row's coefficients on the support, a_ij' = a_ij - s_i |a_ij r_j| /
    (r_j sum_k |a_ik r_k|), makes r an exact ray: r is an exact ray of the
    LP whose coefficients in those rows are changed by at most gamma_k
    relative, the a-priori rounding bound of evaluating the row activity
    in double precision (no double-precision evaluation of the row can
    tell r from an exact ray). The point is feasible within tolP for the
    LP as given, as at an exact claim. It is not a proof for the LP as
    given: a bounded LP whose recession cone opens only under a change of
    its coefficients of that size would be claimed.
  - *Measured* (2026-11-26): gas11 (`check/instances`, costs up to 2e10).
    The dual path declines (`dual_infeasible_after_shift`); the primal
    retry's phase 2 meets an unblocked ray whose residues on 33 equality
    rows are 1e-18 to 1.4e-15 of their rows' magnitudes (a row
    0.01953125 r_a - 1.25 r_q = 0 with r_a = 64 computed as
    63.999999999999815, 13 ulps); one refinement step leaves every residue
    within gamma_k; the chain's standalone step declines again and the
    claim answers Unbounded (presolve on and off, simplex and IPM with
    crossover). The solver object's own solve answers Unbounded on all four.
- **Small-pivot exemption** (primal cleanup and primal phase 2): an
  entering column whose wrong sign is within tolD (flagged only by the
  unboxed rule's tighter threshold, `unboxedCleanupTol`) and whose
  direction has no pivot at or above the pivot tolerance 1e-7 (blocked only
  by smaller entries of B^-1 a_q, or unblocked once those are dropped) is
  exempted for the rest of the solve, as a zero-cost ray is, instead of
  ending the solve Unreliable (`DualSimplex::exemptSmallPivot`, counter
  `smallPivotExempts`). The point is then Optimal by the solver's own
  criterion (dual feasible within tolD, verified); the pivots refused are
  the ones every pivot test of both solvers treats as zero. Measured on
  neos-3754480-nidda_0_100 `-r mip-lp`: two λ columns are negatives of each
  other to 3e-11, B^-1 a_q has entries of 5e-9, d_q = 0.027 tolD; the
  λ-cleanup lane declined these 1,755 times per 300 s run (seed 0), the
  solver object's own solve answered them Optimal; with the exemption the lane answers
  them at the solver object's objective (60 of 60 dumped declines, relative
  difference at most 1.3e-14) and the run's lane declines fall to 80. Unit
  case: `cleanup-neos-3754480-nidda_0_100.blpd` in
  `beers_lp_last_resort_replay` (lane configuration).
- The engine never returns an unverified Infeasible, Unbounded or Cutoff.

### 2.8 Bitwise kernel work

Shipped without a knob, each checked bitwise (status, nodes, LP and cleanup
iterations, bounds, probe fingerprint) on seed panels:

- one fused Optimal-exit scan that also carries the dual infeasibility
  measure to the caller; the dual repair after cost edits visits only the
  edit candidates when the previous exit was clean; the final
  `dualFeasible()` is implied by a clean shift removal (2026-10-25: sp98ic lane
  solve 0.74);
- the entry perturbation visits only columns with a nonzero magnitude, the
  polish check only the dirty basics (2026-10-25: sp97ar 0.980 B&B);
- the eta BTRAN skips slots whose result stays zero, slot arrays keep their
  size across epochs, the update loops accumulate in registers (2026-10-25);
- the compact and Forrest-Tomlin solves fold their clears into the copy
  loops, one expansion loop per mode (2026-10-30: B&B 0.998; every mode at its
  bitwise floor).

### 2.9 Sources

No native-solver source, type or member naming is used in the engine. It is
a statement of sources, not a clean-room claim: the engine was tuned by
comparing its pivot paths with the native solver on the same records.

- **Textbook and literature methods.** Bounded dual simplex with logical
  columns; DSE (Forrest and Goldfarb 1992); Harris two-pass ratio test
  (Harris 1973) with bound flipping (Fourer 1994; Maros 2003; Koberstein
  2005, sections 3.2, 6.2.2); cost shifting (Koberstein 2005, section 4.4,
  eq. 4.36; 6.2.2.3); dual phase 1 by the subproblem approach (Fourer 1994;
  Koberstein 2005, 4.2.1, problem 4.7) and by artificial bounds; primal
  cleanup after shift removal (Koberstein 2005, 6.3.1); Markowitz threshold
  LU with singleton phases and a dense tail (Duff, Erisman and Reid;
  u = 0.1); hyper-sparse solves by depth-first reach (Gilbert and Peierls
  1988; Hall and McKinnon 2005); product-form etas (Dantzig and
  Orchard-Hays 1954); the Forrest-Tomlin update (1972); power-of-two
  geometric scaling (Fulkerson and Wolfe 1962; Curtis and Reid 1972).
- **Recipes adopted as published.** Entry perturbation magnitude
  `100 eps_D + psi |c_j|` (psi = 1e-5), randomised `0.5 (1 + mu_j)`, clamped
  by powers of 10 (Koberstein 2005, eq. 6.36, 6.39, 6.40); the auxiliary
  phase 1's free-variable weight 1e4 (eq. 4.8). Measured against the removed
  native-derived recipe: B&B 1.056 on 14 instances x 5 seeds, of which
  1.03-1.05 is re-seeding alone (A3).
- **Own measured choices.** The perturbation's sign (towards the finite
  lower bound: the perturbed optimum selects the optimal-face vertex with
  least multiplier mass), what and when to perturb (above), the shift
  margin, the adaptive phase 1, the Harris ramp, the refactor cost rule.
- **Modelled on the native solver's observed outcome (no code or
  constant).** Shift-only repair of perturbation wrong signs (2026-10-19), the
  free-column rule (2026-10-19), phase-1 re-entry after a limit (2026-10-21).
- **Removed reproductions** (A3): the native cost-perturbation base and
  sign, the large-alpha fallback, the candidate threshold ramp, a six-pass
  2^±20 scaling replica, the phase-1 free box 1000.

## 3. The factor

Mechanisms: [beers_lp_design.md, sections 3-5](beers_lp_design.md#3-basis-representation-and-the-minor-lu).

### 3.1 Minor LU

- Only the structural minor A11 is factored: singleton pre-elimination,
  Markowitz with threshold 0.1 and a short search, a dense partial-pivoting
  tail past 35 % density; a singular minor is repaired with logicals.
- The build keeps grow-only L / U entry files, locates L rows by vector
  search on long columns, and skips row singletons whose threshold test
  failed while their column is unchanged (2026-11-01, bitwise: build share of B&B
  OR10x500 9.19 -> 6.93 %, panel 0.993; a shadow build compared 177354
  builds bit for bit).
- Released epochs return to a per-factor pool of 8 (`BasisFactor::EpochPool`):
  40 % of mod010's node builds ran on a new allocation before (2026-10-31, panel
  0.994, bitwise). The input pass prefetches the basic column eight ahead.
- The Markowitz order is not reproducible from the previous factor
  (identical pivot prefix 2-15 % of k), so symbolic reuse is not bitwise and
  was not built (2026-10-31).

### 3.2 Eta file and epochs

- An epoch is one factorization of B0 plus its updates, in one of three
  forms: full product form, compact (structural-only etas, logicals
  recomputed), or Forrest-Tomlin on the minor.
- **Mode rule.** Full product form on every engine with the exact-DSE tau
  FTRAN (node, probe, face); the auto rule (compact when the basic columns
  hold >= 60 % of their entries on basic-slack rows) only on the cleanup
  lane. Forcing full etas cut node cycles per iteration on every compact
  instance (OR30x100 49.9k -> 40.7k); seed panel B&B 0.986, OR30x100 0.883,
  OR10x250 0.926; the lane's compact epochs stay (full there: cap6000-0.9
  1.070, ic97 1.163, 2026-10-30).
- **Forrest-Tomlin** replaces either when the moving averages of storage
  ratio and eta share say so (enter at ratio >= 8 and share >= 0.10, leave
  below 4 or 0.05, decided after 16 updates and 16 shadow samples), or
  before the first decision when k >= 15000 (`Tolerances::ftLargeMinor`). Forced on
  or off it loses (enigma-0.9 1.21, ic97 1.75 on; neos-686190 1.16 off; 2026-10-30).
- The eta row index is one 64-byte-aligned pool of 16-byte entries with
  per-epoch 32-bit generations (2026-10-25: eta update 0.49-0.85x per pivot on the
  small LPs, bitwise).
- Every slot carries a serial; `restore(mark)` is valid iff the epoch and
  the slot's serial match, and truncates in O(t) (engine section 5).

### 3.3 Refactor triggers

- The 64-update cap (`Tolerances::maxUpdates`), eta work beyond 2 (F +
  nnz(A[:,S])), a row-index pool beyond 16 (F + m) (the λ-cleanup residuals
  round, 2026-10-24, panel 2: total 0.983, ic97 0.80, no instance losing on 4
  or more seeds), accuracy failures, rejected update pivots, deferred-row
  activation.
- **Past the cap**: an FT or full epoch whose build part of R is at least
  3e6 units (`Tolerances::extendMinBuild`) runs up to 256 updates
  (`extendMaxUpdates`) while the cost rule kappa (t S_t - P_t)
  >= R is not due (2026-10-20). Below that gate, builds of at least 2.5e5 units
  (`Tolerances::extendRelativeFloor`) run on while kappa (t S_t - P_t) <
  min(1, (t / 64)^2 / 16) B (`BasisFactor::extendPastCap`):
  h80x6320d nodes 1.239, cmflsp50 1.160, nursesched-medium 1.125 on 5 / 5
  seeds; the floor keeps cap6000, mod010, OR10x500 and interKP on the cap
  (2026-10-31). Past the cap fresh values still run every 64 iterations, so a
  longer epoch saves the build, not the whole R.
- `Checkpoint::sinceFresh`: an activation counts the checkpoint's own
  iterations since fresh values for an epoch past the cap (without it every
  solve after a restore ran fresh values; sp98ic lost more than the saved
  builds, 2026-10-31).
- Drift measured at a refactor only asks for fresh values.
- **FT stability limits** (`BasisFactor::refactorReason`): bordering growth,
  dead base entries, a row-eta multiplier above 1e4, and the running
  |det(M_t) / det(M_0)| outside [1e-12, 1e12]. The det range ends 55 % of
  neos-1337307's node FT epochs (mean 30.5 updates) and 89 % of
  OR10x500-0.50_2's; switched off it saves neos-1337307 14 % of its engine
  time but costs OR10x500 6.5 %, and neither it nor a fill-read extension
  past the cap clears the c-mech rule (2026-11-15, `measured_negatives.md`).

### 3.4 Checkpoints and epoch sleep

- **Lean checkpoints** (engine section 11): head, statuses, x, d, DSE
  weights, the shift, wrong-sign and infeasibility lists, plus a factor
  mark; 17 (n + m) + 12 m bytes instead of 45 (n + m) + 21 m (M4f); the
  restored state is bitwise the saved one.
- **Shared checkpoints**: a state reached from its base only by zero-pivot
  solves shares the base and is restored by a full bound diff; copying
  instead costs 1.2-2.2x checkpoint bytes (cap6000 60 s: 1.8 -> 4.0 GB,
  -33 % nodes; M4, 2026-10-19).
- **Copy cost**: the bound / cost difference lists are kept incrementally
  from the variables any writer touched since the last checkpoint
  (`noteBoundCost`), and copies of at least 256 KB use non-temporal stores
  (2026-10-31: checkpoint cycles sp97ar 4.89 -> 1.60 G, panels 0.992 and 0.995,
  bitwise, 551k shadow-checked checkpoints). 97-99 % of the sp9x copies are
  never read, but which ones is not visible to the backend.
- **Epoch sleep**: a retired epoch still pinned by checkpoints sleeps at the
  memory check when its eta pools hold more than twice their live entries
  and at least 16 KB more (`FactorEpoch::trySleep`): live prefix kept,
  every buffer's capacity recorded; it wakes into buffers of exactly those
  capacities, unfilled, so every later growth, solve and byte count is that
  of an epoch that never slept. The byte figures the bounds read count it
  awake (`FactorEpoch::bytes()`), `residentBytes()` is what is held. 2026-11-12:
  bitwise on every panel run; max RSS sento1 587 -> 342 MB, pb6 531 -> 293;
  17-19 us per sleep, 14-25 us per wake (0.13-0.47 % of B&B). Bounds on the
  resident bytes instead move trees (B&B 1.009-1.022).

## 4. Adapter routes

### 4.1 Node lane (pair tree)

- **Shape.** The node engine accepts a request only if it is warm, dual
  simplex, no presolve, a positive iteration limit, no raised interrupt, no
  crossed bound and no node-LP trace armed. Anything else is native. A
  request whose time is used up (time limit 0, the last solves of a run at
  its time limit) is the engine's: it answers the time limit at its first
  time check, or the optimum when the solve ends before it. A work limit or work deadline is no shape rule: the engine
  answers such a request under a work limit of its own (section 4.2, dive
  route, "Work deadline"; the same rule for every class).
- **Workspace and states.** One resident workspace per adapter (the model
  loaded once per structural epoch). States in the live slot, the saved
  slot and the cache are pending (a basis to install by a cold start),
  live (their state is the workspace's) or snapshots (a private checkpoint
  plus a factor mark). A live state still referenced elsewhere is copied
  only when another state is about to overwrite the workspace
  (`BeersLpRoute::makeUnique`, copy before mutate).
- **Starts.** The engine needs no native solve to start. A shaped request
  with no engine state (the first solve of a workspace, the first after a
  decline or another native solve) starts the engine cold from the standard
  backend's basis, or from the slack basis when the solver object has
  none (a freshly loaded model), and the engine answers it; the native
  solver stands behind it only through a decline (section 4.6). No engine
  state follows a native solve: a native answer is not re-solved by the
  engine and not checked against it. The cold entry takes the entry
  perturbation from the slack basis and after a decline whose native solve
  ended Optimal (that start stands for the native optimum followed by a
  perturbed warm solve of the next request); the other starts from the
  native basis stay unperturbed (replays of the first tree solves and the
  probe copies' first solves end at the native solver's primal point and
  multiplier mass without it, and the perturbation adds pivots). The
  report counts `native_starts` and `slack_starts`. On the 434 set at
  300 s the starts change 18 of the 355 trees solved by both sides (16
  general instances, air04-0.1 and interKP-500-100-1-6); total time 0.997,
  B&B 0.998, no family above 1.001, 356 against 355 solved (mod010-0.5)
  (2026-11-21).
- **Edit log.** Bound edits fill a `DirtySet`, so a warm solve touches only
  the edited indices; a state reached by a restore takes the edits since its
  epoch from the edit history, else (older than the log, a native solve in
  between, a log longer than (n + m) / 4) a full O(n + m) bound diff.
  The epoch belongs to the adapter's state (`BeersLpNodeState::logEpoch`), not
  to the engine: it is valid while the engine's `boundsMark()` stays (a
  snapshot that shares its base after zero-pivot solves reverts to the
  base's bounds and moves it). Likewise the cached status hash
  (`BeersLpNodeState::basisHash`) is keyed on the engine's `statusMark()`
  (moved by a solve and a row event; 2026-11-14, a squashed PR #49 review item).
- **Basis tags.** `getBasis()` tags the basis with `{serial, generation}` in
  the `LpBasis` payload slot (it survives the tree's basis round trip;
  native ignores it). `setBasis()` (`BeersLpRoute::restore`) resolves, in order:
  the live state by tag, a cached checkpoint by tag, the live state with the
  same statuses, a cached checkpoint by status hash, else a pending engine.
  A restore by tag keeps the incremental verification base.
- **Results.** Optimal, ObjectiveCutoff (verified bound), Infeasible
  (section 4.7, with its ray; `getFarkasRay` returns w = -ybar, the sign
  `storeDualInfProof` expects), IterationLimit, TimeLimit and Interrupted,
  all with a valid basis. The engine's own iteration cap
  (`Result::internalCap`) is not answered: it is booked as a stall decline
  and the request is solved natively. A maximize model is routed like a
  minimize one (the engine exports in the model's sense; a result without
  a bound reports +inf). Status mapping equals native's (a fixed nonbasic reports
  lower / upper by its dual sign), so bases from either side hash alike.
  `basicHeader`, `basisInverseRow`, `tableauRow`, `tableauColumn` are served
  from the engine's factor with native's logical sign; the dual
  steepest-edge weights of the live state are exported by basis position,
  in the engine's own scaled units.
- **Exports.** `resolveLp` reads the primal vectors and owes the dual export
  (`deferDualExport`); an owed export is filled by its first reader, by
  `getBasis`, and in any case before the engine stops being live, so every
  dual vector read is the export of the live state (2026-10-25, bitwise).
  `getBasis` takes a fixed variable's side from that export (2026-10-25). Fixed
  columns' reduced costs are summed row-wise over the rows with y_i != 0
  when the fixed columns hold at least 2x those rows' nonzeros and the last
  export's fixed part held at least 4 m nonzeros (`exportFixedRowwise`;
  2026-10-30: sp98ic nodes at 300 s 1.180x, sp97ar 1.085x, bitwise). Mutable value
  and dual access hands out an export buffer; the engine's x and d stay.
  Export buffers of destroyed or released engines return to a workspace
  pool of 32, which hands them only to an export of exactly their capacity
  (so the engine's counted bytes are those of a fresh buffer). Only buffers
  of the live column or row count are pooled, a full pool trades a stale
  one for a fitting one, and a miss drops the stale ones (2026-11-15: after row
  events the row-sized buffers of the earlier row set never matched again
  and filled the pool, so 75-95 % of the export allocations on cap6000,
  pg5, ic97, lseu and sp97ar were fresh allocations with a zero
  fill). An infeasible solve copies the workspace's ray entries straight
  (`DualSimplex::farkasRayEntries`) instead of through a dense m-vector.
- **Row events** (cuts, aging; M9): appended rows enter with basic slacks
  and exact DSE weight `1 + ||B^-T n_i||^2`, deleted rows with a nonbasic
  slack are exchanged into the basis first, and the factor keeps its epoch
  (appended rows eliminated outside it, deleted rows as ghosts until the
  next refactor, a compaction refactor past max(8, 0.1 m) ghosts).
  Checkpoints keep their row set and are reconciled by row id on
  activation.
- **Cost edits** keep the workspace, the live state, the saved state and
  the cached and kept states. Each state remembers the cost epoch it was
  solved at (`BeersLpNodeState::costEpoch`; the route counts the cost edits
  since the workspace was loaded): the next solve of a state from before
  the last cost edit, and of every pending engine, passes the current
  costs (`Edits::colCost`), and the engine applies the columns whose cost
  differs. That solve runs `Method::kAuto`: a cost change keeps primal
  feasibility and can break dual feasibility, so when the edited state is
  primal feasible and a reduced cost turned wrong-signed the engine runs
  primal phase 2 from it; otherwise (bound edits in the same epoch left
  the state primal infeasible) the dual path repairs the wrong signs by
  flips and cost shifts. An Unbounded answer of that primal phase 2 is
  declined and solved natively, as on every node-route solve.
- **Column and coefficient events** (`addCols`, `deleteColsRange`,
  `deleteColsMask`, `changeCoefficient`) carry the live basis across a
  reload instead of a drop. The engine cannot follow them in place: its
  logical variables are numbered after the structurals, so a column event
  renumbers every logical, and the factor, the checkpoints and the kept
  starts belong to the old matrix. Before the event the route reads the
  live basis (`BeersLpRoute::carryBasis`); appended columns enter
  nonbasic at their finite lower bound, else at their finite upper bound,
  else (free) at zero. A deleted basic column hands its basis position to
  the nonbasic logical with the largest entry in that position's row of
  B^-1 on the live factor (`DualSimplex::replacementLogicals`, one BTRAN
  per deleted basic column; for one deleted column the basis stays
  nonsingular); positions still open (no live factor, no such logical)
  go to the first nonbasic logicals in row order, and the next install's
  refactor replaces whatever is still dependent. The workspace and its
  states are then released (not counted as a drop), the solver object
  applies the event and takes the carried basis as statuses (unrepaired,
  see the layering rules in 1.1), and the next engine solve
  loads the workspace from the edited model and cold starts from that
  basis with `Method::kPrimalIfFeasible`: appended columns at a bound keep
  an optimal basis primal feasible, so primal phase 2 prices in the new
  columns from the old vertex; where the event broke primal feasibility
  (a deleted or changed basic column, a column entering at a nonzero
  bound) the dual path runs as for any cold start. Events in a row before
  the next solve carry the solver object's (carried) basis on; a native
  solve in between ends the carry. A column event on a workspace with no
  live state still drops. `BEERS_LP_NODE_COLS` counts the events
  (section 6). On today's routes no LP edits columns, coefficients or costs
  while a workspace is loaded; these paths serve later routes and are
  pinned by unit tests (section 10).
- **Primal tolerance changes.** A changed primal feasibility tolerance
  (`configure`) keeps the workspace, the checkpoint cache, the kept starts
  and the state of the last solve, which stays readable. The route's next
  solve sets the tolerance on the workspace in place
  (`DualSimplex::setPrimalTolerance`,
  [beers_lp_design.md, section 2](beers_lp_design.md)): the basis is tested
  against the new tolerance, pivoted where it no longer holds, and the
  answer is feasible at the new tolerance. The caller is the tree search's
  rejected-leaf retry, which re-solves one node at 1e-3 of the MIP
  feasibility tolerance (at least 1e-10) and restores the tolerance before
  it reads the answer. Before this rule the restore dropped the state that
  held the answer, and the search read the solver object's values of an
  earlier solve next to the status and objective of the tight solve
  (enigma-0.900000, `-r mip-lp`, 10 s: 1,396 of 1,396 retried points
  replaced, 1,392 of them outside the node's own column bounds; 2026-11-21).
  Checkpoints taken under one tolerance and restored under the other
  rebuild their infeasibility set. The cleanup lane derives its own
  tolerance from the settings and is dropped, but not at once: an answer it
  holds stays readable, and the drop is applied before the next solve, edit
  or basis change. Pinned by
  `tightenedSolve` and `testPrimalToleranceInPlace` (section 10).
- **Drops.** Objective sense and offset, option changes, model loads,
  mutable raw `Highs` access and `notifyExternalChange` drop the engines
  and the workspace. Const raw access synchronises the native state and
  keeps the checkpoints. A drop invalidates the answer of the last engine
  solve: values read after it are the solver object's.
- **Dual tolerance changes.** A changed dual feasibility tolerance
  (`configure`) drops the engines and the workspace too, but `configure`
  only records the drop: the status, objective, values and basis of the
  last solve stay the engine's until the next solve, edit, basis or start
  change or checkpoint call, which applies the drop first
  (`BeersLpRoutes::applyPendingDrop`). The next solve reloads the
  workspace at the new tolerance. Pinned by `tightenedSolve`.

### 4.2 Separation and root routes

The re-solves of a tree node's separation rounds and of cut aging carry the
tree hint and run on the engine with the row events
above; native re-solves there would evict the engine after most cut rounds
(M9). The remaining evictions are `recoverBasis` on backtracks.

#### Root route

The main MIP's root LP of a pure-pair model (no integer columns, at least one
complementarity pair; the models the tree route serves) carries the root
hint, `kLpHintBilevelRoot` with the pair-tree hint, on every solve from a
basis: its re-solves, and the first solve after a model load when the root
starts from a basis (a restart's root that keeps the basis of the model it
replaces)
(`HighsLpRelaxation::setBeersLpRootContext`, set by `evaluateRootNode` for the
whole root evaluation, in-root restarts included):

- the separation rounds' re-solves (`HighsSeparation::separationRound`: after
  propagation, after the cut rows are appended), the cut-aging re-solve
  inside `performAging` / `removeCuts`, `removeObsoleteRows` at the end of the
  root and after a restart's pool cuts are re-added;
- the re-solves of `evaluateRootLp` after the root's propagation, the probe's
  fixings or reduced-cost fixing tightened column bounds;
- the re-solve after the iteration-limit recovery installs the interior point
  basis.

The shape test is the tree route's (warm, dual simplex, presolve not on,
positive limits). The root's requests carry the
cutoff (the incumbent's upper limit), the root separation's iteration cap and
the time limit; a cutoff answer feeds the dual-bound proof and an infeasible
one the Farkas proof as at the nodes, and the cut separators read their
tableau rows from the engine's factor. The engine's state is built at the
first routed solve (workspace load and a cold start from the basis the LP
holds: the native basis of the first solve, or the basis a reload started
from), and cut rows are appended to and deleted from the loaded
workspace in place (section 4.1, row events). Engine answers charge their
effort like every node solve (section 4.8).

Two rules keep the root's outcome the one the native re-solves give:

- **Entry perturbation on the cold entry.** Every root request asks the
  engine for the entry perturbation also when the solve enters from a basis
  (`Request::perturbColdEntry`); tree cold restores keep
  `Config::perturbColdSolves` off. The first routed re-solve is such a cold
  entry, after the root's reduced-cost fixing and propagation, and usually
  the root's largest re-solve. Unperturbed, the dual ratio test lets the
  zero-cost multipliers of the KKT model enter on ties: on the knapsack
  interdiction family the root vertex carried 4-110 times the multiplier
  mass of the native solver's (same objective, same leader and follower
  primal), its intersection cuts bit where the native vertex's did not, the
  cut loop ran up to 7 times the rounds, and the trees grew (interKP-500-100-4-3
  425 -> 39229 nodes; family 1.15x nodes; `beers-lp-root-followup.md`).
- **Hand-over to the tree.** The first tree request after root re-solves
  (`BeersLpRoute::handOverFromRoot`) gives the root's final basis to the
  solver object and drops the workspace; the tree's first node reloads it
  and starts from that basis, as it does after native root re-solves.
  Continuing from the root's engine state (edge weights, in-place cut rows,
  the solves' adaptive choices) changed the tree's pivots on every instance
  and raised the tree's declines on the generalized interdiction family
  sevenfold (228 -> 1592; 1.10x nodes, 1.22x LP iterations).
  `BEERS_LP_NODE_ROOT handovers=` counts them. A
`loadModel` (a restart's rebuilt model, the in-root restart) drops the
workspace; the restarted root's first solve rebuilds it: from the basis the
root starts from, or on the cold route (`bilevel_node_lp_cold_solves`) when
it has none.

**Roots of the other models.** The root of a main MIP with integer columns
(`-r mip-lp`, binarized leaders) or without complementarity pairs and the
root of every sub-MIP (RINS, RENS and the other heuristics' sub-MIPs, at any
level; `evaluateRootNode` sets the context on each MIP's own root LP) carry
the root hint with the integer-tree hint, `kLpHintBilevelRoot` with
`kLpHintMipTree`, on the same solves. A sub-MIP's root LP starts from its parent LP's basis
(`solveSubMip`), so its first solve is a cold entry of the engine from that
basis. The route builds their workspace with the integer-tree settings
(section 4.2, integer-tree route) and tallies them in the `root` row; the
first node of the integer tree takes the same hand-over. The two rules
above hold for these roots too: a root re-solve turns the workspace's entry
perturbation on for that solve (the tree's solves stay unperturbed).
Without it the root vertex grew the trees as on the pure-pair models
(mod010-0.1 under `-r mip-lp`, five seeds: nodes 21-142 thousand with the
solver object's own solve's roots, 85-374 thousand unperturbed, 29-61 thousand
perturbed; bmilplib_460_1 9.1-10.2 / 10.2-15.2 / 9.8-10.3 thousand). A sub-MIP's
`BEERS_LP_NODE_ROOT` line carries its level.

The first solve after every load has the cold route (below), also when
the root LP race runs it (`-j >= 2`: the race's dual simplex solve is that
first solve, and a winning lane's basis is re-solved on this route). Stay
native: a first solve by the interior point start, re-solves
of the first root evaluation while LP presolve is still on (tallied
`unshaped`), and every other LP object of the root (the race's interior
point lanes, the SD probe and EF, the recovery LP; the probe copies have the probe route
from their first solve on, the CLNS and heuristic copies the dive route).
`BEERS_LP_NODE_ROOT` reports the route (section 6).

#### Cold route

The first solve of an LP that holds no basis carries `kLpHintColdStart`:
the main MIP's root LP after every model load (`HighsLpRelaxation::run`
without a valid basis; pure-pair models and models with integer columns
alike, with the hint of the model's tree nodes, which selects the
workspace settings). A root that starts from a stored basis (the first root
basis of a restart, the basis of the strong-duality probe LP) is a warm
solve and does not carry it. `BeersLpRoute::coldSolve` answers it in
stages:

1. **Reduction.** When the solve runs with LP presolve (the request's
   toggle, else the configured one, `LpSolveDefaults::presolve`) and the
   host reduces models, the host reduces the object's LP
   (`BeersLpRouteHost::reduceModel`): the engine implementation runs the LP
   presolve of HiGHS in a presolve component of its own, with the object's
   options and the time left of the solve, keeps the postsolve stack and
   books the presolve work into the object's presolve work counter. No
   simplex runs, and the object's solver state is not touched. The reduced
   LP is a minimisation without scaling. An LP with rows and no nonzeros
   is not reduced (the presolve expects entries in a matrix with rows);
   the workspace solves it unreduced from the slack basis (stage 4).
2. **Reduced LP.** An engine of its own (not the workspace) solves the
   reduced LP from the slack basis in the standalone configuration: the
   certified infeasibility rule, the standalone recoveries and the
   standalone entry perturbation (design, sections 6 and 7), under the
   request's iteration limit, time limit and interrupt flag, with the
   dual simplex whatever the requested method. A request asks for the
   primal simplex for a start it holds primal feasible (PADM's
   alternation) or because the standard dual simplex has no descent
   measure on a cold zero-cost root; the slack basis is no such start, and
   the standalone entry perturbation gives every structural a cost. From
   the slack basis the engine's primal simplex took a multiple of the
   dual's iterations on every measured LP: neos-873061's zero-cost reduced
   root (4846 rows) 75.7k iterations, 16 s against 10.4k, 0.6 s (the
   solver object's own solve's presolved primal 8.0k, 2.1 s; 2026-11-23);
   mushroom-best's PADM 1st block (8577 reduced rows), whose first solves
   of the two PADM runs are primal requests, 10734 against 5617 and 12819
   against 218 (2026-11-24).
3. **Postsolve.** `expandReduced` undoes the postsolve stack on the reduced
   optimum (values, duals, basis) and refines the basis from the postsolved
   point, as the solver object's own solve does before its own clean-up solve. The
   basis goes to the solver object (`setBasis`).
4. **Clean-up.** The workspace is loaded and starts from that basis like
   from any standard basis (`native_starts`): primal phase 2 when the basis
   is primal feasible, the dual path otherwise, with the workspace's
   recovery chain. The answer is the live engine state of this solve; the
   caller reads the basis, the values and duals, the row activities, the
   Farkas ray and the factor's rows from it as after any engine solve.
   On a pure-pair model the root route's re-solves continue on that state
   (no second workspace load), and the first tree request hands over as
   after any root re-solve.

A reduced LP the engine proves infeasible (the standalone engine's
certified rule) is answered `kInfeasible` without a basis and without a
Farkas ray, as the solver object's presolved solve answers it (the MIP's
dual proof needs a basis and is skipped); `reduced_infeasible` on the
`BEERS_LP_NODE_COLD` line. Re-solving the original LP from the slack basis
for its ray cost supportcase19_50_50's root (2.1M columns) about 230k
pivots and the time limit after 15k pivots had proven the reduced LP
infeasible (2026-11-23). Without a reduction (presolve off, nothing
removed, the reduction decides the LP, a reduced LP without rows or
without columns) and when the reduced LP gives no optimal basis otherwise
(unbounded, an engine decline), the workspace solves the original LP from
the slack basis, so an infeasible LP there gets its Farkas ray from the
engine. That solve is the dual simplex for a primal request too (as
the reduced LP's); when it declines,
the primal simplex runs from the slack basis once; it is the path that
answers an unbounded LP (a verified feasible point with a verified ray,
status `kUnbounded`).

A limit that ends the reduction or the reduced LP's solve (time, the
request's iterations, the interrupt) is answered without a basis, as the
solver object's own solve's presolved solve answers it: `kTimeLimit` /
`kIterationLimit` / `kInterrupted`, `basis_valid = false`
(`BeersLpRoute::cold_current`).

Shape rules (a request that fails one goes to the solver object's own solve whole,
tallied `unshaped` by rule): no basis in the backend, dual or primal
simplex, an iteration limit left, no raised interrupt, nothing that needs
the solver object's own solve (a callback chain; a crossed bound wider than the
primal feasibility tolerance is answered Infeasible without a solve, as on
the auxiliary routes). A request whose time is used up is answered
TimeLimit without a basis, as the solver object's presolved solve ends. A
work-limited request is not taken (`clamped`). A decline (no stage
answered) hands the request to the solver object's own solve, which starts from the
postsolved basis when the clean-up declined and runs its own presolved
solve otherwise; the engine's unfinished basis is not handed over.
Declines are counted in the tally row `cold` and, by stage and engine
reason, in the line `cold declines` of `LP routes`; `BEERS_LP_NODE_COLD`
reports the stages (section 6).

The engine's work is charged like every engine solve (section 4.8): the
reduced solve's iteration work at the same rate as the workspace's. The
reduction's own work is counted where the solver object counts its LP
presolve (auxiliary LPs), and not on the root LP, whose native presolve is
not counted either.
`bilevel_node_lp_cold_solves=off` drops the hint.

The same control routes the two LPs of the strong-duality root block
(`HighsSdRootAggregate.cpp`), each built as a routed LP when it is on and
solved once with the cold hint alone (the workspace settings of models
outside the pair-tree route): the first root LP (presolved model and
corner rows), whose optimum decides the test and whose basis seeds the root
LP when no aggregated row is added, and the extended
formulation LP, whose row duals give the aggregated row.

So does the repair LP of a new integer-feasible point
(`HighsMipSolverData::transformNewIntegerFeasibleSolution`): the first
solve of a new repair LP carries the cold hint when it has no work cap.
Its other solves are the repair route's: the warm re-solve from the held basis after the bound edits
that fix the next candidate's integer columns and pair sides, and the cold
redo under the tick cap the warm solve left, both carry
`kLpHintAuxiliary` and take the routes of the heuristic LPs (a solve
without a basis the cold route, the others a warm solve on the node route's
workspace), with the warm or remaining tick cap as the engine's work limit.
The repair LP is always built as a routed LP; its composite has no cleanup lane and tallies its auxiliary requests in the
`repair` row of `LP routes`.

#### Integer-tree route

The integer-tree route takes the tree node LPs that the
pair-tree route does not serve: the main tree of a model with integer columns
(`-r mip-lp`, binarized leaders) or without complementarity pairs (plain
MIPs, models whose exact SD row dropped the pairs), and the tree of every
sub-MIP (RINS, RENS and the other heuristics' sub-MIPs, at any level). The
tree search sets a tree context on the node's LP around each node evaluation
(`HighsLpRelaxation::setBeersLpMipTreeContext`, any MIP level) and a trial
context around strong branching (`setBeersLpTrialContext`); the separation,
aging and conflict contexts of section 4.2 cover the node's other re-solves.
Under these contexts `solveLpWith` gives the request `kLpHintMipTree`, and
`kLpHintTrial` inside a trial context, when the option is on and the LP's
backend routes the hint. Pure-pair main trees keep the pair-tree hint; the
roots of these models carry the root hint with this one (root route above),
probes and side workers get no hint, heuristic searches the dive route's.

- **Shape and workspace.** The shape test is the tree route's. The first
  shaped request builds the workspace with the settings of the probe
  re-solves of such models (no entry perturbation, which moved
  integer-branching trees off the native solver's in the earlier route); the
  first solve starts from the native basis of the root. Cut rows are appended
  and deleted in place (section 4.1), and engine answers charge their effort
  as every node solve (section 4.8).
- **What the tree reads.** Objective, statuses and cutoff answers, values,
  row duals and reduced costs (reduced-cost fixing, dual proofs), the
  verified Farkas ray (conflict analysis), the basis and its tag (the
  children's starts, kept starts) and the factor exports (`basicHeader`,
  `basisInverseRow`, tableau rows) that the tableau separator and the
  degenerate-dual computation read are all served from the engine state. The
  engine exports the dual steepest-edge weights of the live state (by basis
  position, in its own scaled units), which the tableau separator ranks
  its candidates by when it has more than it tries.
- **Start rule.** A node taken from the queue starts from the parent state
  the search named for it (section 5.2) when that state differs from the
  node's bounds in fewer variables (`Engine::boundDifferences`) than the
  start the tree reinstalled; otherwise the start stays. On boxed columns an
  unfix places the column at the bound its reduced cost points to, so no
  start of an integer tree leaves a dual phase 1, and the pair-tree trigger
  (wrong-signed unfixes) would never fire; what the start changes is the
  primal side, one edit per differing bound.
- **Strong branching.** The trial session saves the node's engine state
  (`saveIterate`), each trial applies the child's bounds to it and solves
  under the trial's iteration limit, `restoreIterate` brings the node back,
  and the session's closing re-solve replays the bound changes since the
  saved state, which leaves the node's point, duals and objective as they
  were. Trials skip the start rule.
- **Sub-MIPs.** Each sub-MIP relaxation is its own backend and loads its own
  workspace at its first tree node. The load is a small fraction of the
  sub-MIP's engine wall (`load_s` against `solve_s` on
  `BEERS_LP_NODE_MIP_TREE`), so the route takes sub-MIP trees of every size.

`BEERS_LP_NODE_MIP_TREE` reports the route per backend and the tally row
`mip` of the solving report's `LP routes` block sums it over the run.

#### Dive route

The dive route takes the node LPs of heuristic
searches. Such a search runs on a private copy of a relaxation's LP
(`HighsLpRelaxation` copy constructor, `clone()` of the backend): the
complementarity neighbourhood search CLNS at the root
(`HighsPrimalHeuristics::complementarityLns`, one copy per rung) and the
dives of the stock neighbourhood heuristics on models without pairs. The
search sets a dive context on its LP around each node evaluation and around
the conflict re-solve of an infeasible node
(`HighsLpRelaxation::setBeersLpDiveContext`, set by `HighsSearch` when the
search is a heuristic one, also during the root evaluation), and RENS and
RINS set it around the aging re-solve (`removeObsoleteRows`) on the
search's copy before they build their sub-MIP from it. Under it
`solveLpWith` gives the request the class marker `kLpHintDive` together with
the hint the model's tree nodes carry: the pair-tree hint on a pure-pair
main model, `kLpHintMipTree` otherwise. The workspace settings, the starts
and the accessors are those of that tree route; the tally class is `dive`.

- **Work deadline.** In deterministic mode every CLNS node LP carries the
  rung's work deadline (the budget left, in effort units of the LP). The
  node route takes a work-limited request of any class the same way (the
  dive class is the one that sends them in solver runs). `trySolve` turns
  the deadline into the work the request may still
  be charged, and the engine gets it as `Request::workLimit` in the units of
  its iteration work, divided by `kBeersLpTickScale`, the rate at which the
  effort charge books that work (section 4.8; where the charge cap binds the
  charge is lower, so the limit stays on the safe side). The engine stops at
  the first iteration that starts with the limit spent (`Result::workStop`;
  a deterministic stop, no clock), and the route answers
  `LpStatus::kWorkLimit` with the native status the solver object reports
  for a work stop. The charge of a limited solve therefore exceeds its
  limit by at most the last iteration's work; a request that arrives with no
  work left is answered as a work stop without a pivot. The search reads the
  status as it does from the solver object's own solve (the node is closed, the rung
  ends).
- **Cheap load of a copy.** A copy has no engine state: its first dive
  solve builds a workspace and starts cold from the basis the copy inherited.
  Most of a workspace build is the engine's LP table (scaling the matrix,
  the row-wise copy: 80-85 % of the load on the dense xuLarge models). A
  backend and the copies cloned from it share one slot for that table
  (`BeersLpSharedTable`): the first workspace load of the group builds the
  table and fills the slot, every later load of the group takes it
  (`DualSimplex::load(const LpData&, ...)`), and a clone of a backend with a
  loaded workspace gets that workspace's table. The table is immutable; its
  holders may run on different threads. Two rules make a workspace on a
  shared table the workspace a load of the model would have built:
  - a backend leaves the slot when its matrix, costs, objective sense or
    offset change (every structural event, every cost edit), and takes a
    fresh one;
  - only the table of a load is offered, never one a row event rebuilt
    (appended rows are scaled by another rule than a load uses), and not
    after a cost edit.

  The bounds a load reads (its count of free columns) come from the
  backend's current bounds, and the first solve passes the current bounds in
  full. The slot serves every route's loads, not only the dive copies': the
  probe copies and the tree's reload after the root hand-over take the root
  LP's table too.

`BEERS_LP_NODE_DIVE` reports the route per LP copy (section 6); the tally
row `dive` sums it over the run. The λ-cleanup LPs of a CLNS node carry the
rung's work deadline too; the cleanup lane answers them under the same kind
of work limit (section 4.3).

#### Heuristic LPs

The heuristic-LP route takes the auxiliary LPs of
three primal heuristics and the LP of the stock rounding heuristics. Each
of them owns LP objects outside the MIP's relaxation:

| heuristic | LPs | solves |
|---|---|---|
| dual vertex search (`beers/core/dual_vertex_search.cpp`) | the dual LP D (multiplier columns, the rows that hold only multipliers), the pinned KKT LP, the elastic gap LP | cold start, then a walk: a cost edit of every column and a re-solve, a basis installed by the walk (`setBasis`) and a re-solve, bound edits of the pinned LP per candidate; reads of the basic header, the statuses and tableau columns of D between the solves |
| completion (`beers/core/bilevel_greedy.cpp`) | the follower LP, the relaxation LP (a feasible point of the high-point relaxation), the selection LP over the follower's multipliers | first solve with LP presolve, then warm solves after leader-bound edits; reads of the row and column duals |
| polish (`beers/core/bilevel_rounding.cpp`) | the KKT LP with one side of every pair fixed | warm solves after bound edits, under a work deadline |
| stock rounding (`HighsPrimalHeuristics::randomizedRounding`, `tryRoundedPoint` of the line-search rounding; any MIP level) | a `HighsLpRelaxation` of its own over the MIP's model with the rounded integer columns fixed (`setBeersLpHeuristicLp`, tally row `rounding`) | one solve: with LP presolve when few integer columns are left free (the cold route behind the presolve), else warm from the MIP's first root basis |

With the engine selected, `make_aux_lp(settings, host, owner)`
(`beers/data/aux_lp.h`) builds the first three heuristics' LPs as the engine
composite over the
solver object, with the auxiliary preset unchanged, and every solve
carries `kLpHintAuxiliary` (`aux_lp_hints`). The rounding LP is a
relaxation LP (the engine composite whenever the engine is on); its solves
carry the hint.

- **First solve.** A hinted request on an LP without a basis takes the cold
  route (above): behind the solver object's LP presolve when the request
  or the LP's setting asks for presolve, from the slack basis otherwise,
  dual first and primal second. A work limit or deadline on such a request
  is the engine's work limit in both stages (the reduced LP and the original
  LP); the reduction's own work is charged before the solve starts. A work
  stop inside the reduced LP is answered `kWorkLimit` without a basis, like
  a time limit there. The solve from the slack basis on the workspace takes
  the standalone engine's entry perturbation for that solve
  (`Config::perturbCosted`: every structural, the costed ones as well, at
  every size), as the reduced LP's standalone solve and the solver object's own solve
  perturb: the workspace perturbation leaves costed columns alone, and a
  heuristic LP whose costed columns tie ran unperturbed (ex9_0_100's
  completion follower LP, 40,962 rows, unit costs on unit rows: 20.5k
  iterations, 8.6k of them degenerate, 22.6 s; perturbed 6.0k, 3.2 s; the
  solver object's own solve without presolve 5.9k, 8.9 s; 2026-11-23).
- **Later solves.** A hinted request on an LP that holds a basis is a warm
  solve on the node route's workspace, whatever its presolve field says (a
  simplex solver with a basis runs no presolve either). Bound and row-side
  edits reach the engine through the edit log; a cost edit hands the engine
  the current costs, and the solve continues with primal phase 2 when the
  state is still primal feasible (`Method::kAuto`); a basis the heuristic
  installs is a cold restore on the workspace (section 5.1). Work limits
  are handled as on the dive route.
- **Second attempt.** A warm solve that would decline is tried once more
  by the engine with the primal simplex, from the basis the declined solve
  reached (as the cold route tries dual, then primal). The dual path can
  end with dual infeasibilities left after its shift removal when every
  cost changed since the last solve; primal phase 2 from the reached basis
  finishes those. Only a solve that fails both attempts is a decline.
  `LP routes` reports the second attempts and how many answered.
- **Crossed bounds.** The pinned LPs cross a bound when a pattern
  contradicts a column's box. A request on such an LP is answered
  `kInfeasible` by the composite without a solve when the crossing exceeds
  the primal feasibility tolerance (the interface's bound contract); the
  engine state stays for the next solve, which sees the bounds after the
  next edits.
- **Unbounded.** A verified unbounded answer (a primal feasible point with
  an improving ray, from primal phase 2) is the answer of an auxiliary
  request; on the tree routes it stays a decline.
- **Reads.** Values, duals, statuses, the basic header and tableau columns
  come from the live engine state, as for the root LP.
- **Refined values.** An Optimal answer of an auxiliary request takes one
  step of iterative refinement of its basic values first
  (`DualSimplex::refinePrimal`: the residual of every row in long double,
  solved back through the current factor; counted as `aux_refines` on
  `BEERS_LP_NODE_SPARSE_KERNEL`). The heuristic's point goes to the
  incumbent gate, which checks rows against an absolute 1e-6 in original
  units; on trento1 and biella1 the follower LP of the root completion
  has an equality row of magnitude 1e10 (terms up to 9e9), where the
  solve's own residual (1e-10 in the engine's units) was 2e-5 and the
  point was refused at every root completion; refined, it is accepted
  (2026-11-23).
- **Workspace settings.** Those of an LP outside the pair-tree route
  (section 4.2, integer-tree route): no zero-cost entry perturbation. The
  perturbation returns the optimal vertex with the least multiplier mass,
  and the vertex search starts from the support of the vertex its dual LP
  returns. Measured on the 15 panel instances whose root lane runs
  (2026-11-22): with the perturbation the lane found no point on 3 where
  the solver object's vertex gave one (general20-20-10-20-20-4 and -8,
  general30-20-10-20-20-5) and a better one on 1; without it the first two
  are back at the solver object's point and node count, the third stays
  lost, the gain stays.
- **The interior point start of the dual vertex search.** Without a point
  to start from, the search asks for its dual start LP with presolve and an
  interior point method with crossover. The engine has no interior point
  method: on a routed LP the request is a dual simplex solve (cold route
  behind the LP presolve when the LP holds no basis), and the scaling option
  the search sets for that solve on the other solver is left alone.
- **Effort.** The engine's solves are charged as on the node route
  (section 4.8): its iteration solve work times `kBeersLpTickScale`, booked
  into the solver object's clock, which keeps its auxiliary accounting
  for the reduction and for any standard solve. The two charges are not
  calibrated against each other on these LPs, so a heuristic's work budget
  buys another wall time on a routed LP: the polish LP of eilA101-2_0_100
  (33,016 rows, 1.5 M nonzeros) ends on the same work deadline after 2.2 s
  on the solver object's own solve and after 5.9 s on the engine (2026-11-22).
- **Tally.** Rows `dvs`, `completion` and `polish` of `LP routes`, one per
  owner (`BeersObjectLp::setAuxiliaryRoutes`). A row's `standard` columns
  hold every standard solve of the class: a request the route did not take
  (`unshaped`, with its rule in `not taken by rule`); a declined request is
  returned unanswered (section 4.6). `heuristic declines` lists the
  declines by class and engine reason.

#### PADM blocks

`bilevel_node_lp_padm_blocks` (default on) routes the continuous linear
block LPs of the PADM heuristic. PADM alternates between two blocks
(`beers/padm/padm_block.h`): the high-point relaxation with a penalised
objective and the follower's dual. A block that is continuous and linear is
an LP on its own solver object from its first solve on
([simplex_interface.md](simplex_interface.md#lps-on-their-solver-objects));
with the control on in the block's options, `make_lp_from` builds it with
the engine's routes, tally class `padm block`, and every solve carries
`kLpHintAuxiliary`. The host hands its simplex solver controls to the block solvers
(`simplex_solver_controls`), so the controls of a run decide for its blocks.
Off, the block is the solver object alone and no request carries the hint.

| PADM step | request | route |
|---|---|---|
| first solve of a block (root run; a node run's instance is persistent) | no basis, LP presolve on, dual simplex (primal for a 1st block first solved after the alternation's method switch), a tick clamp when the run has one | cold route: reduction, reduced LP (the dual simplex for a primal request too), clean-up of the original LP; the clamp is the engine's work limit in both stages |
| alternation: new costs for every column, re-solve | basis held, primal simplex, tick clamp, the lanes' stop flag as interrupt | warm solve on the node route's workspace; the cost edit hands the engine the current costs |
| objective cut: a new row, later a tighter right-hand side | basis held, primal simplex | the new row is a structural edit of the composite, the right-hand side a row-side edit |
| warm state of the alternate run (`restore_warm_state`) | `setBasis`, then a solve | a cold restore on the workspace |
| host column bounds | before the first solve: part of the loaded LP | - |

- **Primal requests.** PADM switches both blocks to the primal simplex once
  its first solves are done: between alternations only costs change, so the
  basis stays primal feasible. A warm request of an auxiliary LP whose
  resolved method is the primal simplex is the node route's shape
  (`BeersLpRoute::trySolve`) and is run with `Method::kPrimal`: primal phase
  2 from a primal feasible state, primal phase 1 first from any other (after
  the objective cut tightened). Requests of the pair-tree and integer-tree
  routes keep the dual-only shape rule.
- **Work.** A block's clock is the block work of the solver object
  (`HighsLpWork::kBlock`: policy ticks, the unit of PADM's run
  budgets and of its per-solve clamp). The engine's charge (section 4.8) is
  booked into that clock unchanged, and the reduction reports its work at
  the block clock's presolve price. A request's clamp is the engine's work
  limit; a solve it ends is answered `kWorkLimit`, which PADM reads as its
  budget stop.
- **Workspace settings, second attempt, unbounded answers, reads**: as for
  the heuristic LPs above.
- **What stays a solver object.** A block with integer columns (the 1st
  block when the host certifies integrality for linking columns) is a MIP
  solve of the block's own solver object; its LPs are routed by the other
  controls (tree, dive, cold). A block with a quadratic objective needs a QP
  solver and passes no route.
- **MIP start of a MIP block.** The previous solve's point seeds the next
  MIP solve. When an edit made it infeasible while its discrete values stay
  integral, the solver object would complete it by an LP over the
  continuous columns with the discrete ones fixed, on the built-in simplex
  inside its own run. With the control on that LP is built here instead
  (`complete_mip_start` in `padm_block.cpp`: `make_lp_from` with the fixed
  model, tally class `padm block`, a cold request with the block's time
  limit and stop flag) and the solver object gets the completed point,
  which it accepts without an LP of its own; an LP without an optimum gives
  no start, as the solver object's completion does. A feasible start, one
  with fractional discrete values (completed by a MIP of the solver
  object) and one without continuous columns are passed on unchanged.
  Panel of 2026-11-24 (54 instances, `-r lp-lp`, 60 s): 7 completion LPs
  on 4 instances, all answered Optimal by the engine, none left to the
  solver object; every finished tree unchanged.
- **Trace.** `BEERS_PADM_SUBSOLVE_TRACE` prints a routed solve's iterations,
  status and charged work, and as `engine=` the part of the work the
  solver object's own solve's counters do not account for (the engine's charge; 0 on
  an unrouted block). The raw counters of the solver object's own solve are 0 for a
  solve the engine answered, and the callback readings (`cb_*`) are -1 (a
  callback chain would keep the solve on the solver object's own solve).
- **Reduction under a clamp.** The reduction in front of a cold solve is
  not interrupted by the clamp; its work is charged whole before the reduced
  solve starts, so a clamp below it is overshot by it (2.6e6 policy ticks on
  the budget ctest's instance, 12 ms at the default rate).
- **Measured (2026-11-22/23, 92 instances, `-r lp-lp -t 60 -j 1`, seed 0).**
  5,529 of 5,529 block requests answered, 0 declined; no wrong result;
  control off bitwise equal to the build without the route. Charged work
  per wall second 2.7e8 against 3.0e8 on the solver object over the
  panel (0.28x to 1.7x per instance). PADM rows 36.5 -> 34.4 s. Root rows
  with a point 105 -> 101: the engine's cold solve of
  drayage-25-23_0_100's 2nd block (5,545 x 15,655) ends on its clamp after
  19,721 iterations where the solver object's own solve needs 5,366, and four 2AP05
  main runs stop at another partial minimum.
- **Tally.** Row `padm block` of `LP routes`; its declines by engine reason
  in `heuristic declines`. The line `padm blocks` counts every continuous
  block solve (routed or not) and every MIP block solve, `padm block LPs`
  the route decisions inside MIP block solves.

#### Model-build LPs

The model build solves a few auxiliary LPs of its own before the branch and
bound starts, and the services of user heuristics one during it. With
`bilevel_simplex_solver=beers-lp` each of them is built as the engine
composite (`make_aux_lp` with the run's feature controls,
`beers/data/aux_lp.h`), every solve carries `kLpHintAuxiliary` and the
requests take the routes of the heuristic LPs above: a first solve without
a basis the cold route, every later solve a warm solve on the node route's
workspace, with the same workspace settings, second attempt, unbounded
answer, refined values and effort charge.

| LP | tally row | site | requests | the caller reads |
|---|---|---|---|---|
| Kelley LP of the strategy-value root cuts | `strategy cuts` | `strategy_cuts::add_root_cuts` (`beers/core/strategy_cuts.cpp`) | the high-point relaxation without integrality, presolve off: a first solve from the slack basis, then up to 400 rounds that append one or more cut rows (`addRows`) and re-solve warm, all under the closure's work deadline | status (it stops at anything but Optimal), objective, column values |
| LPs of the follower-policy root cuts | `strategy cuts` (shared row) | `policy_cuts::add_root_cuts` (`beers/core/policy_cuts.cpp`) | four LPs with the auxiliary preset: the master (the high-point relaxation, presolve off, a cut row appended per round), the follower LP (row bounds move per round), the rule LP (dualized form: LP presolve on, objective changes only; constraint generation: presolve off, rows appended) and, with constraint generation, the check LP (the high-point relaxation, objective changes only), all under the step's work deadline | status (only Optimal continues; Infeasible and Unbounded are verdicts on the rule), objective, column values |
| dual completion LP of the user-heuristic services | `user duals` | `KktHeuristics::user_complete_duals` (`beers/core/kkt_heuristics.cpp`), behind `submit_primal` and the other completions of a user heuristic's points | the KKT LP with zero costs, loaded once (auxiliary preset, one thread, presolve off); each completion sets the bounds of every column (the primal block fixed at the point, the multipliers of slack sides pinned at 0) and solves once on a thread of its own under its work limit | status (only Optimal completes), column values |
| dual repair LP of a rejected point | `user duals` | `HighsLambdaCleanup::repairAtFixedPrimal` (`beers/mip/HighsLambdaCleanup.cpp`): a user or heuristic point the feasibility gate rejected on its duals, and the λ completion before a leaf claim of a node relaxation without joint-feasible duals | the elastic closure LP of the λ-cleanup (presolve off, one thread, iteration cap max(10000, 20 x columns)), built once per closure generation (`make_owned_lp`); each repair fixes the complementarity pins and the row bounds at the point and solves warm, then once cold if that is not Optimal, under the cleanup's time limit and work deadline | status (Optimal repairs, Infeasible is a verdict), column values (the elastic slacks' residual) |
| direction LP of the follower unboundedness check | `follower check` | `check_follower_unboundedness` (`beers/core/follower_unboundedness.cpp`) | one solve: the follower's recession cone over the box [-1, 1] (0 on a finite side), maximising the follower objective, LP presolve on, dual simplex, the run's thread count, the check's work and time limit | status, objective (an exact 0 is the "no improving direction" verdict), column values (the direction, certified in exact arithmetic by the caller) |

- **Factory.** The Kelley LP takes the auxiliary preset
  (`make_aux_lp(settings, controls, owner)`), the dual completion LP the
  same with the model's options as host; the follower check's LP is
  configured by its site, so it takes the unconfigured instance
  (`make_owned_lp(controls, owner)`) and keeps the backend's work
  accounting.
- **Cold start.** A request with `LpStart::kCold` on an LP that holds a
  basis (the repair LP's re-solve after a warm solve without an optimum)
  drops the basis and the factorization, as the solver object's own solve does for
  it, and takes the cold route from the slack basis; it used to fail the
  node route's start rule and ran on the built-in simplex
  (s250r10_0_100 `-r lp-lp`: one such re-solve, the run's only built-in
  simplex solve; 2026-11-24).
- **No rows.** A follower without rows of its own gives a direction LP
  over bounds alone. The node route's workspace refuses a model without
  rows for every other request; for an auxiliary request it loads it, and
  the engine solves it with an empty basis matrix (a column with an
  improving cost and an infinite bound is a verified unbounded answer).
- **Measured (2026-11-23, 54 instances across the families, `-r lp-lp`
  and `-r mip-lp`, `-t 60 -j 1`, seed 0).** Kelley LP: 43 of 43 requests
  answered (4 instances), 0 declined. Direction LP: 11 of 11 answered, 0
  declined, every verdict as on the solver object's own solve; on these 11 the LP
  presolve decides the LP and the engine's clean-up takes 0 iterations.
  The dual completion LP does not run without a user heuristic (unit test
  and `beers_user_heur_primal` only). With the three controls off (they
  were removed on 2026-11-30), every
  finished cell is bitwise the build without the routes (41 lp-lp, 21
  mip-lp). With them on, two trees move, both from the Kelley LP: the
  engine's vertices separate another cut set with the same closure bound
  (tree-50_1-5-5_007: 25 instead of 32 cuts, bound 10.8356, 392 -> 338
  nodes in lp-lp, 355 -> 338 in mip-lp; tree-80_2-2-2_002: 11 instead of
  13 cuts, bound 55.8644, 9 -> 5 nodes). Same optimum everywhere.
- **Tally.** One row per LP in `LP routes` (`strategy cuts`,
  `follower check`, `user duals`), its declines
  in `heuristic declines`. The model build runs inside the solve, so its
  rows are part of the run's report.

### 4.3 Cleanup lane

`BeersLpCleanupLane` answers `kLpHintBilevelCleanup` solves with a resident
engine of its own.

- **Shape.** Either objective sense, dual simplex (a primal request only as
  the cold primal start from a basis the caller just set), no presolve, no
  crossed bound, no trace or callback chain, a positive iteration limit,
  no raised interrupt (a request whose time is used up runs into the
  engine's first time check).
- **Work limit.** A request with a work limit or work deadline (the root
  overlay's cleanup LP, the cleanup LPs of a deterministic neighbourhood
  search, the face LP under its relaxation's deadline) is answered by the
  lane: the engine gets what the request may still be charged as
  `Request::workLimit` and stops at the first iteration that starts with it
  spent. The lane charges the engine's iteration work unscaled (section
  4.8), so the limit and the charge are in one unit and a limited solve is
  charged at most its limit plus the last iteration's work. A solve the
  limit ends is answered `LpStatus::kWorkLimit` with a valid basis, the next
  lane solve continues warm from it, and a request that arrives with nothing
  left is a work stop without a pivot. The caller reads the status as it
  does from the solver object's own solve (the cleanup falls back for that node).
  (An earlier form, an iteration cap derived from the remaining work, was
  measured negative in October 2026 and removed: solver_options' Removed
  options. The limit on the charged work itself needs no rate estimate.)
- **Warm and cold.** Warm solves apply the column-bound, row-side and cost
  edits since the previous lane solve and run kAuto (primal phase 2 after
  cost-only edits, else dual); cold requests, the first solve and every
  solve after a decline install a basis (slack for kCold, else the standard
  backend's: after a decline the basis the lane reached) with full bounds
  and costs. A face jump from the node basis is the
  engine's cold primal start (`Method::kPrimalIfFeasible`, weights carried:
  primal phase 2 from a feasible vertex, the dual path from an infeasible
  one, never primal phase 1).
- **Tolerance.** Primal tolerance min(feastol, 1e-9): at 1e-7 the engine's
  optimum left basic logicals up to tolP outside their feastol-widened
  rows.
- **Cold and long solves.** The lane has no iteration cap of its own: a
  solve ends at the optimum, at a certificate or at a limit its caller set
  (iterations, time, work, interrupt). What a long solve needs is the
  weight rule. The approximate update serves the warm node-to-node
  re-solves (a few hundred pivots from weights near the edge norms); over
  a cold start or a long solve it loses the edge norms. Measured on the
  cleanup LPs of eilA101-2 (32916 rows, replay of dumped requests): from
  the slack basis 101777 iterations and 94 s with the approximate update,
  33476 and 41 s with the exact one, 34429 and 39 s on the solver object's own solve;
  cold from the previous node's optimal basis, 11 requests, 20940
  iterations against 7764 and 7043. So
  - a cold solve runs the exact update from its first iteration (its
    install has just seeded exact weights);
  - a warm solve that reaches the long-solve count, max(floor, 3 x the
    EWMA of the iterations of the lane's short Optimal solves)
    (`kLongSolveMult`, `kLongSolveMin`), seeds exact weights at its current
    basis and finishes with the exact update. The floor is 5000 for warm
    λ-cleanup solves and 1000 for the face LP (2026-10-31: below 5000 the
    warm solves of the medium-hard LPs are ordinary node-to-node re-solves).
    Re-seeding matters: switching the update without it left 66666
    iterations on the LP above, with it 33766.

  The engine side is `Request::exactWeightsAfter`; the next solve starts
  with the approximate update again. Until 2026-11-22 the lane stopped at
  that count instead and the solver object's own solve finished the solve
  (`kLaneCapMult`, `kLaneCapMin`). The cap had been set because the lane
  did not converge on the large cold starts where the solver object's own solve did
  (co-100: no optimum in 10000 lane iterations where the solver object's own solve
  needed 5000-7000); the weight rule was the cause.
- **Results.** Optimal, Infeasible (with a verified ray), Unbounded
  (verified), ObjectiveCutoff, and the caller's IterationLimit, TimeLimit
  and Interrupted are answered.
- **Recovery, then decline.** A solve that would end Unreliable restarts
  by itself first, through the engine's recovery chain (the reached basis,
  the entry basis, a standalone solve;
  [design, section 7.2](beers_lp_design.md#72-recovery-before-a-decline)),
  as on the node route. What is left, Unreliable or NotSolved after the
  chain and the engine's own cap (booked as a stall decline), is returned
  unanswered (section 4.6; `unanswered` on `BEERS_LP_CLEANUP`), and the
  λ-cleanup caller keeps the raw values ([lambda_cleanup.md](lambda_cleanup.md)).
  The chain's standalone step perturbs the costs; the lane's own solves
  keep their perturbation rule. A solve that ends unproven infeasible is
  solved once more at the solver object's primal tolerance, from the
  statuses it reached, before it declines: the lane's 1e-9 can leave a row infeasible that
  the standard tolerance admits, and the certified rule never claims it
  (enigma-0.9 under `-r lp-lp`: 14 of 14 such solves answered Optimal;
  `tolerance_retries` / `tolerance_answered` on `BEERS_LP_CLEANUP`). No iteration count of the lane's own sends a solve there; the
  λ-cleanup worker's back-off skips calls after one that ended at the
  caller's iteration limit ([lambda_cleanup.md](lambda_cleanup.md)).
- **Vertex.** The lane's answer is the vertex its pivot history reaches
  from the previous call's basis. Every generic tie-break that makes two
  factorisations agree grows the trees by 5-8 % (2026-10-25), so the lane has
  none.

### 4.4 Face lane

The face LP of the face-canonical branching point
([branching_policies.md](branching_policies.md#7-branching-point-strategies))
is an LP on its own solver object (`BeersObjectLp::setUpRouted`); it
carries the cleanup hint and `kLpHintFaceLp`.

- Start rule (fixed since the landing cleanup removed its switch): after a backtrack or queue pop the
  face solve starts from the node LP's optimal basis with primal simplex
  (the node vertex lies on the face, so it is primal feasible); dives start
  from the previous face optimum with dual simplex unless their bound edits
  exceed a quarter of the columns and rows. 2026-10-24: OR face cells B&B
  0.985-0.990, OR30x100-0.50_10 0.93; the 2026-10-25 dive rule OR30x500-0.50_5 475 ->
  107 iterations.
- A failed node start restores the previous face optimum and finishes with
  dual simplex; after one 1000-iteration failure the rule switches itself
  off for the relaxation.
- The auto selector's face point is the strategy's point (no second solve).
- The face LP's long solves stay on the lane (section 4.3, cold and long
  solves; the long-solve count of a face solve is the cold one). An earlier
  rule that sent the face LP to the solver object's own solve for the rest of a
  relaxation after repeated lane-cap declines went with the cap.
- The relaxation's first face solve runs cold, from the slack basis
  (neos-933966: 14 -> 7 s against the node basis). It carries the lane
  hint, so the lane's cold solve (exact weights from the start, no lane
  cap) answers it; neos-933966_0_100 (2026-11-24, `-r lp-lp`, 30 nodes):
  15,596 lane iterations in 7.8 s, the same `auto` decision and counts as
  with the solver object's cold solve.

### 4.5 Probe route

- **Pass base.** The probe pass's first (warm) solve carries the probe hint
  too: on the probe LP copy's first solve the engine starts from the basis
  the copy inherited (section 4.1, starts). At its Optimal end the pass base
  is checkpointed through `saveIterateForHints(kLpHintComplProbe | ...)`,
  which keeps the engine's state; when the native solver answered the base
  (a decline) no checkpoint is held and the pass chains its sides warm.
  Each forced side restores the checkpoint and replays the bound edits
  since it.
- **Rebase.** Once sides have been decided, the next LP-backed side first
  re-solves the base from the checkpoint and checkpoints it again (its
  effort kept off the probe's gate clock); a capped re-solve keeps its end
  state and continues at the next LP-backed eval (cap 10x the probe cap, at
  least 1000). After two consecutive capped base
  re-solves the pass stops re-solving the base (2026-10-20). The alternatives were
  measured (M11): chain restore 1.4-1.6x native probe LP wall on xuLarge,
  base restore replays every decision, optimal restore loses 36 of 43
  fixings on OR5x250; rebase keeps every fixing, probe LP wall 0.39-0.43x
  of native.
- **No-op rule.** An engine side that needs at most one pivot (the forced
  basic column leaving) leaves the cap-out run unchanged (2026-10-20),
  unless the LP refutes it: a refutation ends the run and the pause
  however few pivots it took (issue #170, 2026-11-28).
- **Search-policy rules (class c-semantic, engine route only).**
  The decision-value gate (`kProbeValueGate`): a batch of decisions after
  which the base re-solve ends Optimal at the checkpoint's objective without
  a pivot, with no propagation refutation or bound change, is idle and its
  sides count as misses (2026-10-21, 2026-10-22). The cap-out miss run: the
  cap-out run is a run of misses, so the restored sides' alternating
  converged misses and cap-outs still pause the LP (2026-10-22). Both are
  constants of the engine route; `bilevel_simplex_solver=highs` gives the
  native pass without them.
- **Capped sides chain** on LPs with at least 10000 rows
  (`kProbeChainCappedRows`, 2026-10-22).
- **Copies.** The pre-sniff copy (its first solve, warm against the pass
  base, starts its engine from the inherited basis and becomes its
  checkpoint) and the parallel pass's side workers run on engines of their
  own backends; no engine state is shared (`beers_unit_lp_threads`). A
  pre-sniff copy whose first solve ends at the copy's iteration cap (or
  without a checkpoint) keeps the route: its sides chain warm on the
  engine, as the native sides do.
- **No hand-over to the solver object's own solve.** Every probe pass runs on the
  engine route, whatever the LP's size and in either clock mode
  (2026-11-24). Two rules that kept a pass native were removed: a size
  gate (passes on LPs with at least 500000 nonzeros and 10000 rows ran the
  pre-feature native pass; 2026-10-24 measurement: square47, co-100,
  s250r10, supportcase6, nursesched-medium-hint03 probe 0.69-1.10 of the
  engine's, every gated instance time-limited either way) and the wall-mode
  rate guard (`bilevel_node_lp_probe_guard`: after a capped engine side,
  native capped sides were sampled and the LP stayed native when the
  engine's wall per capped iteration exceeded 1.2x native's; 2026-10-20:
  capped engine sides 1.4-6.5x native's on square47 / supportcase6 /
  co-100 / irp / nursesched). Both protected against the engine's cost on
  very large probe LPs (sides restarted from the pass base with dense first
  pivots and column-wise PRICE over the whole matrix, capped base
  re-solves, per-copy load and weight seeding, refactoring every ~60
  updates on dense bases), not against a wrong answer; those instances are
  to be measured again on the current engine.
- The probe workspace takes no zero-cost entry perturbation outside the
  pure-pair case (MIP-node workspace settings).

### 4.6 Decline: the request is returned unanswered

- An Unreliable answer declines the episode. With
  `bilevel_simplex_solver=beers-lp` no other simplex stands behind the
  engine: the composite returns the request unanswered
  (`BeersLpRoutes::answerDeclined`): status `kUnknown`, call status
  `kError` (native status: the solver object's solve-error code), no
  primal or dual solution (`primalValuesValid()` / `dualValuesValid()`
  false, the value and dual vectors read as zeros of the model's current
  size, `currentSolveState()` returns the same outcome, no Farkas ray),
  the trivial bound of the model's sense as the objective, the engine's
  pivots as the iteration count and `route = kUnanswered`, until the next
  solve. The basis the declined attempt reached goes to the standard
  backend's basis store, so the next shaped request starts the engine from
  it (section 4.1, starts). Until 2026-11-25 the built-in simplex solved
  the request in the same call (the fallback).
- An LP without rows is the engine's too (an empty basis matrix): until
  2026-11-25 the tree routes refused a workspace for it and the built-in
  simplex answered (a unit model of `beers_unit_compl_branching`).
- What the callers do with it (checked 2026-11-25 by runs that drop a share
  of the engine's answers, both modes): the node LP (`HighsLpRelaxation::run`)
  takes the error path: once more from scratch with LP presolve (the cold
  route), else the node stays open with its parent's bound (no prune, no
  bound, no reduced-cost fixing); a pair-tree node without an LP answer is
  branched on a branchable pair (rejected-leaf candidates) instead of being
  closed; a strong-branching session whose restoring re-solve is unanswered
  leaves the node's point as copied when the session opened (the error path
  releases the engine state behind it), and the engine state a decline
  abandons stays alive until the next decline (`BeersLpRoute::retired`); a fully fixed node that no attempt answers is closed with its
  bound kept in the global lower bound (`HighsMipSolverData::noteUnsolvedNode`;
  an exhausted tree then ends with status Unknown unless the incumbent is
  within the optimality limit of that bound); λ-cleanup keeps the raw
  values; the heuristics' auxiliary LPs (DVS, completion, polish, repair),
  PADM blocks (a solve error: `NUMERIC`), probing and strong branching treat
  it as not solved and give up or score nothing.
- Finite simplex iteration limits are honoured: a finite request overrides
  the sticky configured limit (tree LPs normally carry one of 10000 or
  more); interrupts and wall limits are checked during preparation and
  repair.
- Decline reasons (`beers::lp::Decline`): accuracy, drift, unproven
  infeasibility, pivot rejected, dual infeasible after shift removal,
  stall, no factor, no model, interrupted, unproven unbounded, bad edit.
- Before the engine returns Unreliable for a rejected pivot, for dual
  infeasibility after the shift removal or for a stall, it restarts by
  itself: from the basis the attempt reached, then from the basis the solve
  started from, each installed afresh; then, for every reason, it solves
  from its start basis once more in the standalone configuration with the
  entry perturbation
  ([design, section 7.2](beers_lp_design.md#72-recovery-before-a-decline)).
  A restart that answers is an ordinary engine answer (`route =
  kSpecialised`, no standard solve, the state stays live); only a solve
  no step answers declines as above, from the basis the last
  step reached. Before the third step (2026-11-21) the other reasons
  declined at once; the numbers that follow are the first two steps'. On the 434 set at
  300 s the restarts cut the declines from 1634 to 1083 of 17.5 M node LPs
  and change 22 of the 356 trees solved by both sides; total time 1.001,
  B&B 1.000, no family above 1.003, 356 against 356 solved (2026-11-21).
  The restarts answered 734 solves (645 from the reached basis, 89 from
  the entry basis). Of the remaining declines 701 are drift (the mine
  instances), 245 unproven infeasibility, 144 pivot rejected and 10 dual
  infeasible after the shift removal; drift and unproven infeasibility
  are outside the restarts.
- The standalone step has four last resorts of its own (design, section
  7.2): a leaving row whose ratio-test candidates are all below the pivot
  threshold pivots on the largest one down to the update tolerance, from a
  fresh factor; the rows rejected as unproven are met once more right after
  a refactor, where the absolute rule (section 4.7) can claim, before the
  solve declines; the absolute rule claims by its guarantee, gap - errM >=
  (1 - 1e-6) t, in place of its two sufficient conditions; in the primal ratio tests of the cleanup after the shift
  removal and of primal phase 2 entries below the pivot tolerance do not
  block. They act only inside the step, so trees without a solve that
  reaches it are unchanged. On the 32 instances whose integer-tree, tree,
  probe and root solves reached the built-in solver in the 434 campaigns
  (2026-11-24, 300 s, seed 0) the built-in solves fall from 330 to 83, and
  from 271 to 10 without enigma-0.900000 `-r lp-lp`, whose remaining ones
  are cleanup-lane LPs the certified rule leaves unproven (section 4.7).
- After the chain, a solve that no step answered but whose standalone step
  met a leaving row passing the tolerance test is answered Infeasible by
  the tolerance claim (section 4.7, `Result::recovery = kStandalone`,
  `Result::proof = tolerance`, or `exact` for a finite ray a certified
  workspace refused); only the rest declines.
- Declines are rare: campaign `e27aef395` had 157 of 4.78 M node LPs
  (espresso) and 161 of 8.23 M (lungo). The relaxed Farkas rule (2026-11-10, node
  lanes until 2026-11-15) raised the unproven-infeasibility declines (338 ->
  297125 on the strict Farkas study's panel, 99.4 % native Infeasible); the
  cost sat on enigma-0.5 (B&B 1.199, the decline path 22 % of B&B in the
  decline-path study).
- The native start from the engine's basis keeps the native solve at 0.08
  iterations per decline on enigma-0.5 (12.8 without it; the decline-path study).
- Since 2026-11-15 the node lanes claim by the native solver's absolute rule
  (section 4.7), so the unproven declines are gone where native would
  prune anyway: over five seeds enigma-0.5 17582 -> 9, enigma-0.9 25457 ->
  666 (the rays the absolute rule refuses, plus other reasons), lseu 153 ->
  0, sento1 105 -> 11. The other reasons (pivot rejected, dual infeasible
  after shift removal; general30's 606) are unchanged.

### 4.7 The infeasibility rule

When the dual ratio test finds no candidate for leaving row r (basic
variable p), the engine fixes the multipliers ybar first (one refinement
step, tiny entries dropped: below 1e-12 max |ybar| on a nonbasic logical,
and those on an infinite row side that the ratio test rejected), computes
z = ybar^T A in long double and, with
b_j the bound each z_j pairs with,

    M = sum_j z_j b_j,  errM = the rigorous rounding bound of M,
    gap = -M            (the violation left with every column at its best
                         true bound, as computed; the exact gap is at
                         least gap - errM).

- **Certified** (every lane): M + errM + tolP sum_j |z_j| / scale_j < 0,
  i.e. infeasible with every bound, structural and row, moved by tolP in
  original units, as in the cutoff bound. Infeasible with this ray.
- **Absolute** (node lanes; the native dual simplex's standard): if the
  certified test fails, the artificial bounds are released and a fresh
  factor is retried (x_B and d recomputed, no update since); then, with
  t = tolP / scale_p the tolerance by which the row was selected, the claim
  needs (1) p beyond its true bound by the row selection's own comparison,
  (2) gap > t and (3) errM <= 1e-6 gap (in the recovery chain's standalone
  step (1) and gap - errM >= (1 - 1e-6) t, the guarantee (2) and (3)
  give; design, section 7.2). An absolute gap, not one
  charged tolP times the ray's norm. A ray on an infinite side beyond
  rounding never claims. Cost shifts and perturbations do not enter: the
  no-candidate outcome depends on the pivotal row and the bounds only.
  - *Sound for the LP as given.* z = ybar^T [A, -I] is evaluated from the
    fixed ybar, so sum_j z_j x_j = 0 on the LP and at most M* (the exact M)
    inside the true bounds. (2) and (3) give -M* >= gap - errM >=
    (1 - 1e-6) t > 0 with the whole rounding of the evaluation charged: no
    point satisfies the rows and the bounds exactly. Only rounding is
    charged; infeasibility of the tolP-relaxed LP is the certified test.
  - *Units.* z_p = +-1, so gap and errM are in p's scaled units and t is
    tolP of p's original units expressed there; the scale factors are
    powers of two, so the test reads the same in original units.
  - *One threshold.* A row is selected beyond t and an Optimal answer needs
    every row within t, so a stricter claim leaves rows that can be neither
    claimed nor accepted. Until 2026-11-21 the claim compared gap - errM
    with max(t, tolP): a continuous column bounded at v - tolP that the LP
    holds at v is violated by tolP (1 + 1e-10) after rounding, errM (1e-14)
    exceeded that sliver, and every such node LP declined (97 % of the
    integer-tree declines of the 434 under `-r mip-lp`, 1.23 M, on clique
    interdiction; the native solver claims the same LPs). A column scaled
    by more than 1 had t < tolP and a band (t, tolP] that was selected but
    never claimable. (3) keeps the comparison with t exact where the gap is
    resolved to rounding and refuses where it is not: a row of 1e6
    coefficients off by 1e-6 at bounds of order 1 is 1e-12 when scaled,
    below the rounding bound of M, and is not claimed.
- **Ray repair.** A structural with an infinite side whose z_j is beyond
  the rounding bound of its evaluation voids the ray. When z_j is the
  residue of a cancellation between rows (BTRAN error of ybar on a
  nonbasic column the ratio test passed over), one of j's rows takes it:
  ybar_i -= z_j / a_ij, on a row whose logical then pairs with a finite
  bound (rows whose other columns the change leaves off their infinite
  sides first, then rows already in the ray, then the largest |a_ij|), at
  most four times per check.
  The repaired vector is evaluated and tested exactly as any other ray, so
  the repair changes which vector is tested, never the test: a feasible LP
  has no vector that passes. lseu-0.900000 under `-r mip-lp`: 12 integer-tree
  node LPs whose ray carried 2.5e-11 on a multiplier column (200 times the
  rounding bound, z_j / sum |ybar_i a_ij| = 3e-13) were declined as
  unproven; with one repair each all 12 are claimed with a ray that proves
  them in exact arithmetic, and the 19 of seed 3 (z_j = 4.8e-15 on a basic
  column, 2.2 times its rounding bound, where the first row choice moved
  the residue onto a free column) as well (2026-11-24).
- Neither: the row is rejected for the solve (`absolute_refused=` counts
  the finite rays the absolute rule refused: gap within t, or not resolved
  beyond rounding); with no row left the solve
  ends `Unreliable(unproven_infeasible)` and the adapter declines to
  native.
- **Tolerance claim, the last resort after the recovery chain**
  (`DualSimplex::toleranceCandidate`, `DualSimplex::recover`; owner
  decision 2026-11-24: a tolerance-based claim where no exact proof
  exists). Only when every step of the chain (section 4.6) left the solve
  Unreliable. During the chain's standalone step every leaving row r
  (basic variable p) that has no ratio-test candidate from a fresh factor
  (candidate tolerance 1e-9, the boxed candidates flipped, the artificial
  bounds released) and that no exact rule claimed is tested once more on
  the multiplier vector the exact tests fixed: logical entries pointing at
  an infinite row side are dropped (z is evaluated from the vector without
  them), and for the structurals on an infinite side the mass
  mu = sum |z_j| is summed instead of voiding the ray. With t = tolP in
  p's units, a candidate needs
  1. p beyond its true bound by the row selection's comparison;
  2. mu <= 1e-9 (the candidate tolerance): the columns that could move the
     row on an unbounded side have |alpha_j| below the ratio test's
     tolerance, in sum;
  3. gap - errM >= (1 - 1e-6) t over the finite part (rounding charged);
  4. R = (gap - errM) / mu >= t / u, u = 2^-53.
  The candidate with the largest R answers the solve Infeasible after the
  chain, from the basis the standalone step reached, installed afresh (a
  live state, as after any answer); its ray is exported. Before it, a
  standalone step that met a row whose entering column is below the
  candidate tolerance only in the scaled LP restarts once from the basis
  that pivots it in. While the step has a candidate (a tolerance claim,
  not an exact proof, which no restart replaces), that attempt answers
  only with a proof that the LP is feasible at tolP: a point within tolP
  of every bound and row in exact arithmetic, if need be the point of a
  solve with the row sides tightened by their rounding bounds
  ([beers_lp_design.md, section 7.2](beers_lp_design.md#72-recovery-before-a-decline)).
  Rows that hold only within the rounding of their terms are what the
  claim's own condition calls undecidable, so the engine's usual
  acceptance of an Optimal point does not refute it.
  - *A feasible LP the radius does not exclude* (issue #223, presolve off
    and on). Four columns, five rows, entries 1 to 1e13; every feasible
    point has x1 >= 1e6 and x0 - x1 near 1/3. The leaving row
    3e6 x0 - 3000001 x1 <= 0 (scaled by 2^-26) has one entering column,
    x1 (scaled by 2^-6), at 2.3e-10 in the scaled LP and 1.0 in original
    units; mu = 2.3e-10, gap 0.0149, t = 1.5e-15, R = 6.4e7 against
    t / u = 13: claimed Infeasible. R is in the columns' scaled units and
    t in the leaving row's; read in original units the same vector has
    R = 1e6 against tolP / u = 9e8 and is refused, but so is the
    infeasible enigma-0.500000 seed 7 node LP above (R = 1.4e8 against
    9e9; 1.4e11 against 7.2e10 scaled), which the built-in simplex
    calls infeasible as well. The radius alone does not tell the two
    apart, so (4) stays; the restart answers the feasible LP Optimal
    before the claim is reached.
  - *The vector without the relative drop.* Forming the ray sets the
    multipliers of nonbasic logicals below 1e-12 max |ybar| to zero
    (`Config::farkasDropRel`), on rows with a finite side too. Unlike the
    other drops, nothing in the check needs it, and it is not free: each
    dropped multiplier moves z_j off zero on the basic columns of its row
    by ybar_i a_ij, and ybar^T B = e_r^T holds there only up to that move.
    On a free basic column the residue is far above tau_j and goes into
    mu. When a row fails the test and the check dropped such a multiplier,
    the same refined vector is tested once more with those entries kept
    (`Counters::toleranceUndropped` counts the candidates that passed only
    then). It is one more multiplier vector, evaluated and tested exactly
    as the first: the conditions do not change, so no feasible LP with a
    point inside the radius can pass. enigma-0.500000 under `-r mip-lp`
    (the node LPs of random seeds 4 and 7 that the chain left unanswered;
    2026-11-27): with the drop, the ray had entries on free basic columns
    1.5 to 220 times tau_j (mu 5.9e-12 and 8.3e-13 against the 2.1e-12
    and 8.2e-13 that (4) allows). Without it, the same columns are at
    4e-19 to 4e-16, below tau_j. What is left in mu is the tableau
    entries of order 1e-13 on nonbasic unbounded columns, which are
    genuine (6.5e-13 and 1.0e-13), and both pass (4) with a margin of 3
    and 8.
  - *Moving the mass off nonbasic columns.* When neither vector passes and
    the mass sits on nonbasic variables (structurals on an infinite side,
    logicals dropped for an infinite row side; at most 8), rows of B^-1
    are added to the vector (`DualSimplex::toleranceMix`): t_q times row q
    moves z_j by t_q alpha_qj and puts t_q on the basic variable of q,
    whose finite bound t_q must pair with (either sign with two finite
    bounds, t_q < 0 with only a lower one, t_q > 0 with only an upper one;
    structurals only, not the leaving row); z stays zero on the other basic
    variables. One
    variable: the eligible q by decreasing |alpha_qj| (at least 1e-9), up
    to 8 trials; several: one Gauss-Jordan solve with complete pivoting.
    Each t goes into the right-hand side of ybar^T B = e_r^T + t^T, ybar
    is refined towards it, and the result is tested as above; the one with
    the least mass seeds the next round (at most 4). Every vector is only
    proposed (`Counters::toleranceMixed`, `toleranceMixes`). A candidate
    of the default vector is preferred to those of the further vectors
    whatever the radii, so a step that had one claims the same ray. enigma-0.500000
    `-r mip-lp` seed 10 (in the solver; the dump does not replay it): the
    mass is 1.29e-12 on a slack column of an equality row, 2.2e-13 is
    allowed (gap 0.25, t = 1.28e-4 scaled). The structural with the
    largest |alpha| (16) left 2.4e-13, the next one (|alpha| 2) 2.3e-26:
    claimed with radius 1e25.
  - *What it proves.* On the LP sum_j z_j x_j = 0 and the finite part is
    at most -(gap - errM) inside the true bounds, so every point that
    satisfies the rows and the finite bounds exactly has a column on an
    unbounded side with |x_j| >= R (scaled units). By (4) one rounding of
    a product a_ij x_j at that magnitude already exceeds t: the claim
    excludes only points whose feasibility a check at tolP cannot decide
    in double precision. It is not a proof for the LP as given, and a
    point beyond the radius can still be feasible with a wide margin
    (issue #223 above: slack 1e4 on the leaving row at x1 = 1e7). With mu = 0
    (a finite ray: on a workspace with the certified rule) it is the
    absolute rule's exact proof.
  - *The standard dual simplex* claims from a fresh rebuild with the
    same kind of test: row multipliers below 1e-9 and those on infinite row
    sides dropped, the coefficient mass on infinite column sides at most
    1e-9 (`small_matrix_value`), gap > tolP, no rounding charged, no (4).
    The claim here is stricter in (3) and (4) and is tried only after the
    exact rules and the whole chain.
  - *Kinds* (`beers::lp::ProofKind`, `Result::proof`, for Unbounded as
    well, section 2.7): `certified`, `exact` (absolute rule; or this claim
    with mu = 0), `tolerance`.
    No consumer treats them differently (next items); the lane counts its
    claims (`tolerance_claims=` on `BEERS_LP_CLEANUP`, the node routes on
    `BEERS_LP_NODE_SPARSE_DECLINE`), and both lines count the answers by
    kind (`infeasible_proofs=certified:,exact:,tolerance:` and
    `unbounded_proofs=`; the lane prints them when nonzero).
  - *Entries ignored by their rounding bound make a tolerance proof.*
    Every rule above (certified, absolute, the claim after the chain)
    ignores an entry z_j on an infinite side when its long double value
    satisfies |z_j| <= tau_j = 2 (nnz_j + 1) u sum_i |ybar_i a_ij|: it
    cannot be told from zero at working precision. The vector is then a
    certificate only up to that rounding. Such a proof is reported
    `tolerance` whenever one ignored entry (value 0 in long double
    included, for a column with an infinite bound) is not exactly zero:
    the exact sum of the products ybar_i a_ij of the stored doubles
    (`ExactSum`) has a nonzero sign (`DualSimplex::farkasExactSign`). It
    is `certified` or `exact` only when every ignored entry is exactly
    zero. This is a label: the tests that decide a claim, and so every
    answer, tree and ray, are unchanged (owner decision 2026-11-26). The
    same holds for an entry with |z_j| <= tau_j charged against its finite
    side while the other side is infinite: its exact sign may pair it
    with the infinite side, so the proof is `tolerance` unless the exact
    sign is the evaluated one or zero.
    An entry with |z_j| <= tau_j (value 0 included) on a column with both
    sides finite is not ignored: either sign is possible, so its rounding
    bound (tau_j + 2u |z_j|) is charged to the gap's error bound with
    max(|l_j|, |u_j|) in place of the bound its evaluated sign selects.
    The primal ray of an Unbounded answer has no such skip: its signs and
    row residues are decided exactly (section 2.7); only the claim of
    section 2.7 within the rows' rounding is `tolerance`.
  - *Measured* (2026-11-24, replay of the dumped declines of
    neos-3754480-nidda_0_100, node configuration): lp-lp 201 dumps, 132
    answered by the claim (34 pair-tree node LPs: the solver object's own solve
    Infeasible on all; 97 heuristic auxiliary LPs: the solver object's own solve
    Infeasible 12, Unknown 85, of which its presolved solve finds 41
    Infeasible, 33 Optimal and 11 Unknown; 1 cleanup LP: Unknown). The 33
    have optima with |x| of 1.1e12 on two columns that are negatives of
    each other to 1e-10, the radii of their claims are 1e12-1e13; the
    heuristic gets no point either way (Unknown before). R over all claims
    1e11-1e15. mip-lp 287 dumps: 2 pair-tree node LPs, both the standard
    solver's Infeasible.
- **λ-cleanup lane: certified, then the chain's claim at the standard
  tolerance** (`Config::certifiedInfeasible`, set by
  `BeersLpCleanupLane`). Its Infeasible answers are subtree prunes on
  feastol-widened rows, not node-LP statuses. At the lane's own primal
  tolerance (1e-9) only the certified rule claims (`Config::toleranceClaim`
  off: such LPs are often feasible at the standard tolerance); the lane's
  re-solve of an unproven infeasibility at the standard tolerance (section
  4.3) takes the chain's claim as well. On enigma-0.900000 `-r lp-lp` that
  answers every decline left by the certified rule (rows with gaps of
  about 7.7e-6 against tolerances of 2e-6 whose finite rays fail the
  relaxed test; the solver object's own solve, warm from the engine's basis, answers
  these LPs Infeasible as well: 256 of 258 such fallbacks over six runs
  of the previous round, 2 Optimal). Until 2026-11-24 they declined (16-73
  per run). Replayed open loop on the traced cleanup LPs of seeds 0 and 2
  (835472 and 860283 calls, `beers-lp-cleanup-replay`, against the
  solver object's own solve on its own path): the lane prunes 9 more times than
  before on seed 0, all 9 prunes the solver object's own solve makes as well (missed
  prunes 9 -> 0); the 31 and 5 prunes the solver object's own solve does not make
  are the same before this rule (the lane's own certified answers); seed 2
  identical.
- **The ray is exported for every claim.** Its only node-LP consumer,
  `HighsLpRelaxation::storeDualInfProof`, aggregates rows by sign (w > 0
  with the upper side, w < 0 with the lower, infinite sides skipped) and
  folds columns against global bounds, which gives a valid inequality for
  any w; conflict analysis re-checks the proof against the local domain
  (and returns at once on pair models).

Why (owner decision 2026-11-15): the relaxed test declined node LPs
that native then pruned anyway. The decline-path study: 86-93 % of enigma's
declined LPs are
feasible once every bound is loosened by tolP, so no ray could pass, while
native's absolute gap prunes them; the decline path was 22 % of enigma-0.5's
B&B. The census of the absolute infeasibility rule (8 cells x 5 seeds, 46457
claims the relaxed rule
declined): native warm from the engine's basis (what every decline did)
answers Infeasible on 46309, Unknown 144, Optimal 4 (0.009 %); a cold native
solve answers Optimal on 87 (0.19 %). All 91 are infeasible in exact
arithmetic (at 1e-9) and feasible with every bound loosened by tolP: the
epsilon-ambiguous residue where native's own verdict depends on its start.
The rule's panel (12 cells x 5 seeds): 0 stop-the-line; enigma-0.5 B&B per node
1.14-1.25x cheaper on every seed, base / new 0.979, 0.946, 1.165, 1.087,
1.419 (geomean 1.107) with the tree moving both ways (nodes 29710 -> 35793,
30239 -> 37785, 23739 -> 25417, 26591 -> 30145, 34063 -> 27369);
enigma-0.9 1.031 at equal nodes (cap); the other ten cells 0.984-1.014.
The trees move because the solves after a claim start from a different
engine state than after a decline (degenerate LPs then end at another
optimal basis); conflict cuts are not involved (none are generated on these
pair models, and suppressing the Infeasible dual proofs leaves the trees
bit-identical).

The exact-inequality form the strict Farkas study replaced pruned nodes
infeasible by 1e-8 but tolerance-feasible (32 on that study's panel, all
enigma-0.9); the absolute rule
does not: both the violation and the gap must exceed tolP. Unit tests
`testToleranceEdges`, `testInfeasibleAtTolerance` (a column bound at v -+
tolP on a column held at v: claimed a few units in the last place beyond
the tolerance, Optimal just within it), `testFarkasWithinTolerance` (both
rules on the same LPs, plus an enigma-shaped badly scaled LP), adapter test
`sparseScaledInfeasible`.

### 4.8 Effort charge

- `effort()` is native ticks plus the engine's charged work: its own
  iteration work (`BasisFactor::iterationWork`: 2.5 per factor line entry
  reached, 7.5 per eta, 1.25 per live eta entry, 3.75 per result entry, over
  the column, DSE and row solves; installs are not charged, as native's
  INVERT is not), scaled by the constant 0.59 (`kBeersLpTickScale`,
  2026-11-15, `lp_iface/BeersLpEditLog.h`). Until 2026-11-25 the charge was
  capped at 1.5 x (iterations + 1) x the native ticks per iteration of the
  solver object's own solve's solves on the same instance once 2000 of them were
  sampled; those solves were the declines' fallback solves, so without the
  fallback the cap could no longer arm and was removed (in the 434
  campaigns of 2026-11-25 only neos-3754480-nidda_0_100 and sing44_0_100
  under `-r mip-lp` had that many).
- The routes book the charge (the node and cold routes', the cleanup
  lane's) through their host into the object's synthetic tick counter
  (`cumulativeSyntheticTick`), and the cold route's presolve work into its
  presolve work counter: the adapter's `effort()` reads those counters, so
  it is the object's own solves' work plus the charge, as the composite's
  clock was. The charge is all-in (iterations, refactors and pricing of an
  answer at one scale); the build and scan counters
  (`cumulativeBuildSyntheticTick`, `cumulativeScanWork`) take no part of
  it, so the auxiliary and block clocks, which weigh those counters, see
  the charge once.
- No floor (dropped 2026-11-15). The former floor at 0.7 x the same unit (M8b: the work
  counter under-charged native's ticks per iteration 2-3x) aimed at native's
  ticks per iteration, which is no wall measure once the engine runs those
  iterations faster: on h80x6320d it bound on 99 % of the charges, doubled
  them and held the clock at 2.29x native's ticks per wall second (1.14x
  without it); on nursesched-medium it added 13 % (0.56x -> 0.49x without).
  Panel without it (20 cells x seeds 0-4, node caps): B&B 0.999, trees
  identical on every cell but h80x6320d, where the λ-probe gates see the
  lower charge and pin less (89 -> 47 pins per run, probe 2.5 -> 1.3 % of
  B&B, B&B 0.989; at 300 s without the node cap nodes +0.3-1.5 % and gap
  0.625 -> 0.622 % on every seed).
- The scale (the tick rescale, 2026-11-15): the work units match native's
  ticks per iteration
  (0.5-1.2x), but the engine runs those iterations 1.3-2.1x faster, so the
  unscaled charge ran 1.03-2.41x native's ticks per wall second on the
  probe cells (median 1.70). Scaled, a charged tick costs about the wall of
  a native tick on the OR / general30 trees (0.95-1.06x); sento1, pb6 and
  interKP-500-100-4-1 sit at 0.55-0.70x, lseu-0.9 at 1.41x. No engine
  counter predicts native's per-cell rate, hence one constant. The
  cleanup lane is not scaled: its charge runs 0.72-1.70x native's
  (geomean 1.03, 10 lane cells), since its units cover only 0.26-0.52 of
  native's ticks per iteration on the small cleanup LPs. Panel (21
  cells x seeds 0-4, 300 s): B&B 0.961, no seed-robust loss, wins
  interKP-500-100-4-1 0.50 (root probe decides more sides) and h80x6320d
  0.96. The λ-probe's yield and deep gates price node LPs in these ticks
  (`HighsLambdaProbeWorker::kWorkPerTick`, 0.4 probe work units per tick
  since 2026-11-15, calibrated on native rates): the engine route's probe work
  per charged tick is 0.95-1.08x native's on the OR / general30 probe
  cells, with the four outliers above at 0.79-1.82x.
- Measured and left as they are (the tick-clock follow-up, measured_negatives.md): the
  cleanup lane's flip / `kOther` / install solves stay uncharged (charged
  with the scale they would move the lane to 0.81x native's rate; they add
  0.17-0.36 of its units but 6-14 % of its wall, and the lane's shortfall
  in units is its skipped DSE tau FTRAN and the uncounted PRICE / ratio /
  update work); cap6000-0.9 stays at 12x native's rate, because its native
  node LPs cost 206 us per LP at 1.41 iterations per LP, per-call overhead
  no tick sees, which native's PRICE entries (`cumulativeScanWork`) cover
  only to about 9 %: a scan term at PADM's weight 0.25 on the native clock
  would bring cap6000 to 4.2x and shift every other native tick budget by
  3-37 %.
- Engine / native ticks over the same records are 0.46-2.43 (M4f, 13
  replay traces); against wall at the policy rate the charge is 0.01-5.4x
  (the tick calibration). A wall-fitted model lost at seed-panel scale (the
  tick calibration, removed).
  A request with a finite work limit or deadline is answered under an
  engine work limit in the units of this charge (node route: the remaining
  work divided by the scale; cleanup lane: the remaining work), so a
  deterministic budget binds on the charged quantity itself.
- The node route's clock is the synthetic ticks plus this charge only. The
  auxiliary-LP terms (scans, presolve, postsolve; `HighsLpWork::kAuxiliary`, 2026-11-16,
  determinism.md "Auxiliary-LP clock") are set by `make_aux_lp` on the
  bilevel heuristics' LPs and are off on the node-LP backend and the
  λ-cleanup lane's instance.
- Wall time including initialisation, declined attempts and checkpoints is the
  performance criterion.

## 5. Kept starts and the memory budget

### 5.1 Checkpoint cache

- `BeersLpStartStore::remember` records every stored node basis; the next
  derive snapshots it before the workspace is overwritten, so a
  tag-addressed `setBasis` reinstalls it bit for bit. Only 39-86 % of the
  copies are ever activated, but skipping the rest needs basis lifetimes the
  backend cannot see (ceiling 0.4-1.0 % of B&B, 2026-10-25).
- Tiers: 0 recent (LRU, 128 entries, `kRecent`), 1 frequent
  (requested twice, 16), 2 root (first checkpoint of a workspace
  generation, 2), 3 plunge (first record after a far restore: a cold start
  or a hit more than 64 records old, 4). Measured access pattern (M4d): DFS
  backtracks re-request at LRU distance <= 128 (mostly <= 32); every
  evicted miss was a plunge start re-requested after a 130-250-record dive.
- Byte bound max(64 MiB, min(1 GiB, 256 x the largest entry's bytes))
  (`BEERS_LP_CACHE_MB` fixes it), on the honest bytes of the entries;
  eviction order recent, frequent, plunge, root.

### 5.2 Parent start for queued nodes

- A node taken from the queue keeps no basis, so its solve started from the
  previous plunge start, a checkpoint carrying pair fixings the node does
  not have; unfixing them gives fresh reduced costs far on the wrong side
  and a dual phase 1 (OR10x500-0.50_8: 2313 such solves, 110 unfixed pair
  rows each, 679k of 907k node-route iterations; 2026-11-01).
- The search records with every queued node the state its parent's basis
  came from (`LpStartTag` in `HighsNodeQueue::OpenNode`; `keepStart` at
  branching and queueing, `releaseStart` when the node's stack entry goes,
  `preferStart` when `installNode` takes the node up).
- `BeersLpRoute::parentStart`: when a node solve off the edit log would leave a
  wrong-signed unfix (`Engine::wrongSignedUnfixes`) and the named parent
  is still held (kept or cached), the parent is the start; else the start
  stays. Starts without a wrong-signed unfix are untouched, so trees that
  never need one stay bitwise.
- The h80x parent-start repair against the nearer-start rule it replaced
  (which chose starts with
  fewer wrong signs but many fixings to add and lost h80x6320d a quarter of
  its gap): h80x gap at 300 s 0.666 % on 10 seeds against 0.698 before both
  rules and 0.868 with the nearer start; OR 0.50 cells 0.859; 0 objective
  disagreements.
- On an integer-tree workspace the rule compares bound edits instead
  (section 4.2, integer-tree route): the named parent is the start when it
  differs from the node's bounds in fewer variables than the reinstalled
  start; every named parent of a node solve off the edit log counts as a
  trigger for the kept budget.
- On dual-degenerate node LPs (ic97_potential: 81-90 % of the nonbasic
  finite-range variables at zero reduced cost) every start lands on another
  optimal vertex and the choice moves the tree, not its cost; no gate kept
  both sides' gains (2026-11-12).

### 5.3 Kept-state budget

- Kept states live outside the cache, keyed by serial with the holders of
  the nodes naming them; at most the budget in honest bytes and at most
  budget / `Engine::startBytes()` states (a released lean state).
- **Budget growth** (`BeersLpStartStore::keptBudget`): a kept state serves
  nothing but a parent trigger (section 5.2), so the budget starts at
  32 MiB and doubles each time the store's trigger count doubles (1, 2, 4,
  8, 16 triggers: 64, 128, 256, 512, 1024 MiB); the cap is 512 MiB
  until the store evicts a live kept state and 1024 MiB after that (the
  2026-11-15 eviction gate; 1024 MiB always from 2026-11-14; 512 MiB
  before). The count grows
  on triggers, served or not: an unserved trigger is the demand the floor
  failed. It outlives a dropped workspace (`clear`). Before the kept-budget
  growth rule trees
  without a single trigger (nw04, mod010, air05) filled the whole budget
  (2026-11-12). The growth rule's panel (5 seeds, 300 s, base = fixed 512
  MiB, the cap then):
  - trigger cells reach the cap before they lose a parent: OR5x100 (_5,
    _7), OR30x100-0.50_9, sento1, pb6 and ic97 keep identical trees on 27
    of their 28 solved seeds (served / triggers unchanged), RSS unchanged;
  - no-trigger cells hold 0-37 MB of kept states instead of 506-512 and
    lose 538-575 MB of max RSS (nw04 0.90x, mod010 0.66x, air05 0.57x,
    l152lav-0.5 0.68x);
  - their trees still move: the memory check's period max(64, entries / 4)
    counts the kept states, so with few of them the cache byte bound is
    enforced more often (l152lav-0.5 seed 0: cache byte evictions 2.6k ->
    38k, cold restores 37 -> 107), and nw04 evicts live states at 512 MiB
    as well, so its tree follows the eviction schedule either way
    (diverged before node 2000); the moves are deterministic per seed and
    go both ways: nw04 gap worse on 3 of 5 seeds (mean 0.671 -> 0.699 %),
    l152lav-0.5 better on 3 of 4 (one seed newly solved), air05 and
    mod010 even;
  - few-trigger trees lose some parents kept before their triggers
    (neos-686190: served 130 / 160 -> 58 / 150, B&B 0.999); h80x6320d
    (1.1 MB states) is neutral (gap 0.616 -> 0.615 on matched pairs).
- **1024 MiB cap** (2026-11-14, 19 cells x seeds 0-4, 300 s, base = 512 MiB
  cap, both with the growth rule; pairs within one L3 group):
  - the cells that still evict live parents at 512 MiB gain: OR5x100-0.25_5
    B&B 0.926 (better on 5 / 5 seeds, kept_evicted 42k -> 0 median, served
    / triggers 64 % -> 100 %), OR5x100-0.25_7 0.974 (better on 3 / 5, the
    time-limited seed's gap 7.32 -> 7.23 %), h80x6320d gap better on 5 / 5
    (0.637 -> 0.628 % mean, served 2233 -> 5058 of about 7800 triggers);
  - cells fully served at 512 MiB fill the larger cap all the same (kept
    peak 980-1022 MB) and are neutral in time: OR30x100-0.50 _5/_6/_7/_10
    0.994-1.010, sento1 0.991, pb6 0.989; OR30x100-0.50_9 1.029 (worse on
    2 / 5 seeds); the 2026-11-12 measurement's 1.7 % loss on fully served
    cells did not repeat;
  - the cost is RSS on trigger cells only: +170-230 MB median max RSS on
    OR30x100-0.50 and sento1, +100 pb6, +240 / +461 OR5x100 _7 / _5, +306
    h80x6320d, +419 ic97, +596 cap6000; the no-trigger cells (nw04, mod010,
    air05, l152lav-0.5) hold 0-32 MB as before and their RSS is unchanged
    (per-run ratio 0.976-1.012, kept and resident peaks identical);
  - 256 MiB evicts live parents on four of seven OR cells (B&B 4-10 % worse
    on 18 of 20 seeds) and worsens the h80x6320d gap on 5 / 5 seeds (2026-11-12,
    fixed budget).
  - campaign `34249b18b` (2026-11-15, against `21e4f061c`): OR5x100-0.25_5
    1.102 (live evictions 40603 -> 0), _7 1.029, OR30x100 cells 0.97-1.00,
    sento1-50 and pb6-50 neutral; honest retained peak up to 1974 MB
    (neos-1337307), the cells without parent triggers 300-1000 MB lower
    than before the growth rule (`internal/beers_lp_completion.md` section 6).
- **Eviction gate** (2026-11-15; arms 512 MiB cap / 1024 MiB cap / gate, run
  together in one L3 group, seeds 0-4, 300 s, node caps on the
  time-limited cells): the cap opens at the first live eviction
  (`kept_evicted` > 0, from either bound); both bounds read the budget
  again after each eviction, so only the opening eviction is spent at
  512 MiB.
  - cells that evict no live state at 512 MiB run bitwise as with the
    512 MiB cap (38 of 42 runs: OR30x100-0.50 _5/_6/_7/_9/_10, sento1-50,
    pb6-50 seeds 0-4, the no-trigger controls and small cells seed 0;
    interKP-500-100-4-1 differs in `kept_budget_mb` only, its early live
    evictions at 32-64 MiB open the gate at a 32 MB kept peak) and get
    the 512 MiB memory back: retained peak 1035-1071 -> 538-582 MB, max
    RSS -170 to -230 MB median on OR30x100-0.50 and sento1, -100 MB on
    pb6; B&B against 1024 MiB 0.991-1.027 (their 512 MiB trees);
  - the three seeds of those cells that do evict at 512 MiB (OR30x100-0.50
    _5 seed 2, _7 and _9 seed 3) open after one eviction;
  - cells that evict live before the budget reaches 512 MiB (OR30x250-0.25_9,
    cap6000, nexp-150-20-8-5, neos-1337307) are bitwise the 1024 MiB form;
  - the others evict one live state, then hold the 1024 MiB form's states:
    OR5x100-0.25_5 B&B 1.061 against 512 MiB (better on 9 / 10 seeds) and
    0.987 against 1024 MiB (worse on 2 / 10); OR5x100-0.25_7 1.002,
    h80x6320d 1.000 (gap 0.906 -> 0.907 % at 33000 nodes), ic97 0_100
    0.997 (10 seeds, 4 worse / 4 better), ic97 50_50 0.956 (lottery: its
    solved seed 3 never evicts, so it runs its 512 MiB tree); pg5 at
    380000 nodes 0.983 (worse on 4 / 10, better on none, same LP
    iterations; the 512 MiB cap runs fastest there, 0.963 against the
    gate), its 300 s gap 2.974 -> 2.968 % (512 MiB: 2.928).
- Over the byte bound the oldest kept states first give up their factor
  marks and export buffers (`Engine::releaseForStart`, cursor-ordered);
  a released start is claimed through `DualSimplex::activate`'s invalid-mark
  path (refactor from the checkpoint's basis, its values kept), so it is
  still the parent's vertex. Only then is the oldest keep evicted. On LPs of
  a few hundred rows a kept state was about 90 % factor epoch (sento1 228
  KiB per state, 2026-11-11); campaign `1f54cae28` recovered the OR losses of the
  first honest-byte campaign (OR family 1.024).
- Liveness is the holders alone (2026-11-14, X28): `keepStart` sets the tag's
  holder (`LpStartTag::holder`); every copy of the tag keeps it;
  `HighsNodeQueue` drops the tag of a pruned node. There is no keep count:
  `releaseStart` (the stack node's tag is about to go), the take-up of the
  named node (`takeParent`) and a named node not taken up (`prefer`) are
  hints to look at that entry now, and drop it only if no other copy holds
  it; the other dead states are released at the next sweep before any live
  state is evicted; the state named for the next solve is never evicted.
  Kept states belong to one workspace generation. `installNode` moves the
  start tag out of the node it takes up (`popBestBoundNode` hands it the
  queue slot, which otherwise kept the tag until reuse). 2026-11-14: bitwise on
  the 60-cell identity list (ic97 seed 0 included) and on all 57 solved
  pairs of the 19-cell, 5-seed memory panel (B&B 0.998).

### 5.4 Memory tally and bounds

- `beers::lp::MemoryTally` counts every engine, checkpoint, factor epoch
  (L/U, eta file, maps, A21 copies) and LP table once, however many entries
  share it. A checkpoint's bytes are by capacity, computed once at
  checkpoint time (`Checkpoint::heldBytes`).
- `BeersLpStartStore::memCheck` recounts the cache, then the kept states beyond
  it, then the live states and the workspace pool every max(64, entries / 4)
  records plus keeps; the count bounds act alone in between, so the byte
  bounds may be exceeded by the entries added since. Epoch sleep runs in the
  same pass: each state's retired epochs sleep just before the const tally
  counts that state (2026-11-15), so an epoch's resident bytes are read after its
  sleep, as when all sleeps ran first.
- **Incremental kept tally (2026-11-16).** The recount walks the cache, the live
  states and the pool, but not the kept states: a kept snapshot whose entry
  alone holds it, and whose checkpoint is held only by such kept snapshots
  (a group: zero-pivot children share their parent's checkpoint), is
  *sealed*. Nothing but the store reaches a sealed state and a snapshot
  changes only through calls on it, so its figures (`SnapshotPart`: own
  bytes, checkpoint bytes, the epoch it pins, its row-set table) stay as
  read when it was sealed. The store keeps running sums of the sealed
  states (lean / heavy), reference counts of the epochs and tables they
  reach, and walks only the unsealed states (new keeps since the last
  recount, states shared with the cache or the live slot, and groups
  unsealed since). A group is unsealed when a member is handed out
  (`takeParent`) or released for a start (its checkpoint changes); an erase
  (dead, evicted, released hint) takes the entry out of the sums. Sealed
  states are 97-99.9 % of the kept-state visits the walk made (2026-11-16 census:
  cap6000, pg5, OR5x100-0.25_5, lseu-0.5).
  - Every figure the bounds read is a property of the set of objects
    counted, except the lean bytes (the bytes the released states add,
    counted in map order); they are read only under kept pressure. The
    recount counts lean states first (the most any order gives) and, under
    pressure, recounts them after the heavy ones; when both agree every
    order does, otherwise a walk in map order decides (`tally_walks`; 3 of
    1119 recounts on cap6000, none on the other three).
  - Every 64th recount (every one in debug builds, with an assert) walks
    every kept state as before and compares all figures; a mismatch
    (`tally_verify_mismatch`, must be 0) takes the walk's figures and
    unseals every group. `checkTally()` and the `keptTallyIncremental`
    test in `TestBeersLpNodeLp.cpp` recount and compare after random keeps,
    names, take-ups, prunes, releases and evictions.
  - Measured (2026-11-16, 12 cells x seeds 0-4, node caps of the 2026-11-14 B&B
    anatomy of the landing tip): every run
    identical to the walk's base in status, bounds, nodes, LP iterations,
    ticks and every non-timing `BEERS_LP_*` counter (120 / 120 pairs, default
    and layout-aligned builds), `tally_verify_mismatch=0` everywhere.
    Recount wall (`mem_s`, mean of 5 seeds) cap6000 2.24 -> 0.41 s,
    OR5x100-0.25_5 2.69 -> 0.57, pg5 1.74 -> 0.74, lseu-0.5 0.19 -> 0.10;
    B&B new / base on the four cells 0.981 (default builds) and 0.986
    (both arms `-falign-functions=64 -falign-loops=32`), all 12 cells
    0.988 / 0.994. The sweep of dead keeps (`sweepKept`) and the release
    scan (`releaseKept`) still visit the kept states (0.04-0.85 s and
    0-0.70 s per run on these cells).
- The total is published as `retainedBytes()` (atomic, readable from any
  thread); `HighsMipSolverData::memoryStop` adds it over the workers' LPs to
  the open-node estimate it compares with `mip_max_tree_memory`.
- The tally counts `sizeof` of the engine (424; 448 before the holders-only
  liveness round moved the
  hash and the edit-log epoch to the adapter), checkpoint (648),
  factor-epoch (2696) and eta-file (424 / 416) objects, so changing those
  sizes moves the bounds and, on memory-bound runs, the tree (the squashed PR
  #49 review fixes' member
  deletions and capacity-counted checkpoints moved ic97 seed 0 from 423741
  to 448709 nodes; the structure refactor). The liveness round's 448 -> 424
  moves the memory-bound trees
  (ic97 seed 0 448709 -> 453089 nodes; OR5x100, OR30x100-0.50_7, cap6000,
  l152lav-0.5, mod010) and none other; the 19-cell, 5-seed panel is
  neutral (B&B 0.998 on 57 solved pairs, max RSS 1.000).

## 6. Report lines

`BEERS_LP_NODE_LP_REPORT` makes each backend print its lines once
(`reportRoutes()`, called by the destructor for owners that did not). Every
line is `NAME key=value ...`; seconds and giga-cycles are timing (omit
REPORT in exact-log tests), every other key is deterministic. The
identity panels of the squashed PR #49 review fixes and the structure
refactor compare every non-timing key of every line.

| line | printed when | keys |
|---|---|---|
| `BEERS_LP_NODE_LP` | the backend attempted a node-route solve or started an engine | `attempts` (shaped requests), `accepted` (engine answered), `declined` |
| `BEERS_LP_NODE_DETAIL` | same | `cache_hit` / `cache_miss` (tag lookups of `setBasis`), `size_refused` (workspace refused by shape), `load_refused` (by the engine's load), `accepted_pivots` (buckets 0, 1, 2-4, 5-16, 17+), `no_state_declines`, `finite_iter` (attempts under a finite iteration cap) |
| `BEERS_LP_NODE_CUTOFF` | node backends | `checks` (full L(y) checks), `below`, `noclaim` (no finite bound), `claims`, `screens`, `screen_skips`, `predicted` (skipped by the failure estimate), `refined` (unrefined bound needed the refined y), `passes` |
| `BEERS_LP_NODE_PROBE_CUTOFF` | probe backends | `level`, `checks`, `below`, `noclaim`, `claims`, `screens`, `screen_skips` |
| `BEERS_LP_NODE_PROBE` | probe backends | `solves`, `shaped`, `accepted`, `declined`, `iters`, `native_starts`, `engine_s`, `native_s`, accepted by status `optimal` / `cutoff` / `infeasible` / `limit` / `other` |
| `BEERS_LP_NODE_ROOT` | the backend was offered root re-solves | `level`, `solves`, `shaped`, `accepted`, `declined`, `iters` (of the accepted ones), `native_starts`, `loads` (workspace loads by root re-solves and by the root's cold first solve; more than one: rebuilt after a reload), `handovers` (first tree solves after root re-solves that restarted the engine from the root's basis), `unreliable` (declines by reason), `unshaped` (by the first shape rule failed: `presolve`, `work`, `method`, `cold`, `other`) |
| `BEERS_LP_NODE_MIP_TREE` | the backend was offered integer-tree solves | `level`, `solves`, `shaped`, `accepted`, `declined`, `iters` (of the accepted ones), `native_starts`, `loads`, `load_s` / `solve_s` (workspace loads and engine solves of the backend), `engine_s` / `native_s` (accepted solves; declined or unshaped ones, whole call), `trials`, `trial_accepted`, `trial_declined`, `trial_iters`, `parent_triggers` / `parent_starts` (named parents compared, taken), `warm` / `cold`, `unreliable` (declines by reason), `unshaped` (as for the root route) |
| `BEERS_LP_NODE_DIVE` | the backend was offered dive solves (an LP copy of a heuristic search) | `level`, `solves`, `shaped`, `accepted`, `declined`, `iters` (of the accepted ones), `native_starts`, `loads`, `shared_loads` (loads on the shared table of the model), `load_s` / `solve_s` (workspace loads and engine solves of the copy), `engine_s` / `native_s`, `work_limited` (shaped solves with a work limit or deadline), `work_stops` (ended by it), `no_work` (arrived with no work left), `work_allowed` / `work_charged` (effort units over the limited solves), `warm` / `cold`, `unreliable` (declines by reason), `unshaped` (as for the root route; a work limit is no shape failure here) |
| `BEERS_LP_NODE_COLD` | the backend was offered cold solves | `level`, `solves`, `shaped`, `accepted`, `declined`, `no_basis` (answered without a basis: at a limit, or infeasible from the reduced LP), `reductions` (presolve runs), `reduced_optimal` (reduced LPs solved to an optimal basis), `reduced_infeasible` (reduced LPs proven infeasible, answered without a basis), `reduction_skips` (nothing removed, decided by the reduction, or not loadable), `reduced_iters` / `cleanup_iters` / `direct_iters` (engine pivots on reduced LPs, of clean-up solves, of solves of the original LP from slack), `reduce_s` / `reduced_s` / `expand_s` / `original_s` (presolve, reduced solve, postsolve, original-space solves including the workspace load), `failed_reduced` / `failed_cleanup` / `failed_direct` (stages that gave up, by engine reason) |
| `BEERS_LP_NODE_MIP` | always | `level`, structural `drops`, of which by `row_add` / `row_delete` |
| `BEERS_LP_NODE_ROWS` | always | append / delete batches and rows, `event_drops` (events that still dropped the engine), `active_deletes`, `block_refactors` (forced by a block slack leaving), reconciliations (`reconciles`, `_appends`, `_drops`, `_active`) |
| `BEERS_LP_NODE_COLS` | always | `cost_edits` (cost-edit batches a loaded workspace took), column and coefficient events that carried the basis: `add_events` / `cols_appended`, `delete_events` / `cols_deleted`, `repairs` (deleted basic columns replaced by a logical chosen on the live factor), `fills` (positions given to the first nonbasic logicals), `coef_events` |
| `BEERS_LP_NODE_ROWS_LAYOUT` | always | live row-layout `builds`, `ftran` / `btran` solves through it, `block_entries`, `compaction_refactors` |
| `BEERS_LP_NODE_SPARSE` | always | `loads`, `native_starts` (engine starts from the standard basis), `slack_starts` (from the slack basis), `cold`, `warm`, `full_diffs`, `zero_pivot`, logged `edits`, `status` by engine status, `iters`, `declined_iters`, `log_replays` (restores served by the edit history) |
| `BEERS_LP_NODE_SPARSE_CACHE` | always | lookups (`hit_self`, `hit_tag`, `hit_same`, `hit_hash`, `cold_restore`), `parent=starts/triggers/held/named`, `kept_peak`, `wrong_unfix`, `derives`, `snapshots` / `snapshot_mb`, `shared_snapshots` / `shared_mb`, `activations`, `activation_failed`; memory: `retained_mb` (last recount), `retained_peak_mb`, `cache_peak_mb`, `kept_peak_mb`, `kept_budget_mb` (the kept budget reached), `peak_epochs`, `peak_tables`, `kept_dead` (released, no holder), `kept_evicted` (live, by the bounds), `kept_released`, `cache_byte_evictions`, `mem_recounts`, `mem_s`; resident: `resident_peak_mb`, `cache_resident_peak_mb`, `epoch_sleeps`, `epoch_wakes`, `sleep_released_mb`, `sleep_gcycles` / `wake_gcycles` (timers only); incremental tally (section 5.4): `tally_walks` (full kept walks: verification and the lean order rule), `tally_verify_mismatch` (must be 0), `tally_sealed_peak` (most kept states counted from the sealed sums) |
| `BEERS_LP_NODE_SPARSE_DECLINE` | always | decline-path seconds (`engine`, `sync`: the hand-over of the reached basis), the solves after a decline (`next_solves`, `next_cold`, `next_activation_refactors`, `next_seconds`), `strict_failed` (absolute-rule claims whose ray fails the relaxed test, i.e. the claims the relaxed rule declined), `absolute_refused` (finite failing rays the absolute rule refused too), `tolerance_claims` (solves answered by the recovery chain's tolerance claim, section 4.7) |
| `BEERS_LP_NODE_SPARSE_TICKS` | always | `charged` |
| `BEERS_LP_NODE_SPARSE_TIME` | always | seconds of `warm`, `cold`, `declined`, `standard` (standard solves of requests the route did not take), `load`, `derive`, `snapshot`, `activation`, `sync`; `unreliable` by decline reason |
| `BEERS_LP_NODE_SPARSE_RECOVERY` | always | the engine's recovery restarts before a decline ([design](beers_lp_design.md#72-recovery-before-a-decline)), by the decline reason of the solve's first attempt: `fresh_tried` / `fresh_answered` (restart from the basis the attempt reached), `entry_tried` / `entry_answered` (from the basis the solve started from), `standalone_tried` / `standalone_answered` (the standalone solve from the start basis), and the restarts' iterations `fresh_iters`, `entry_iters`, `standalone_iters`; `unreliable` on `BEERS_LP_NODE_SPARSE_TIME` counts the solves no step answered |
| `BEERS_LP_NODE_SPARSE_KERNEL` | always | `refactors`, `bound_flips`, `shifts`, `primal_cleanups`, `stalls`, `accuracy`, `weight_seeds`, kernel `gcycles` (refactor, chuzr, btran, price, ratio, ftran, tau, verify, eta; `BEERS_LP_TIMERS=1`), `rejected_rows`, `aux_refines` (auxiliary LP answers whose basic values one refinement step moved, [heuristic LPs](#heuristic-lps)) |
| `BEERS_LP_NODE_SPARSE_REFACTORS` | always | refactors by reason, `extra_gcycles`, `pass_gcycles` |
| `BEERS_LP_NODE_SPARSE_FACTOR` | always | refactor calls and phase cycles, minor builds and their averages (`k`, `nnz`, `fill`, `singletons`, `markowitz`, `dense`, `schur`), dense builds and area |
| `BEERS_LP_NODE_SPARSE_BOXED` | always | Optimal-exit boxed wrong-sign `scans`, `hits`, `flips`, `gcycles` |
| `BEERS_LP_CLEANUP` | the lane solved | `solves`, `warm`, `cold`, `answered`, `not_shaped`, `unanswered` (declines returned unanswered), `status` by engine status, `full_edits`, `edits` by kind, `iters`, `primal_iters`, `seconds`, `ticks`, `unreliable` by reason; when non-zero `long` (solves that reached the lane's long-solve count, the Optimal ones among them, their iterations), `work_limited` (solves under a work limit or deadline) with `work_stops` (ended by it), `no_work` (arrived with nothing left), `work_allowed` and `work_charged`, `cold_slack*`, `tolerance_retries` / `tolerance_answered` (unproven infeasibilities solved again at the standard primal tolerance, those that ended Optimal or Infeasible) / `tolerance_claims` (those answered by the recovery chain's tolerance claim, section 4.7), `primal_start*` |
| `BEERS_LP_CLEANUP_KERNEL` | the lane solved | `refactors`, dual, primal and extra kernel giga-cycles (timers only) |

**Solving-report rows (always on).** Independently of the `BEERS_LP_*` lines,
every route decision also feeds a process-wide tally
(`lp_iface/LpRouteTally.{h,cpp}`: relaxed atomics, reset when a bilevel
solve starts), so the counts cover the main relaxation, its worker and probe
clones, the λ-cleanup and face LPs and sub-MIPs together. The main MIP's
solving report prints them after `Synthetic ticks` when any LP carried a
route:

```
  LP routes          55620 of 55687 hinted solves answered by the engine, 0 unanswered
                     tree: 38890 offered, 38890 answered, 0 unanswered, 0 unshaped, 0 clamped; it 130148 engine, 0 unanswered, 0 standard; 1.39s engine, 0.00s standard
                     probe: 202 offered, 202 answered, 0 unanswered, 0 unshaped, 0 clamped; it 329 engine, 0 unanswered, 0 standard; 0.00s engine, 0.00s standard
                     cleanup: 16588 offered, 16521 answered, 0 unanswered, 0 unshaped, 67 clamped; it 93334 engine, 0 unanswered, 0 standard; 0.43s engine, 0.00s standard
                     root: 7 offered, 7 answered, 0 unanswered, 0 unshaped, 0 clamped; it 70 engine, 0 unanswered, 0 standard; 0.00s engine, 0.00s standard
                     not taken by rule: tree time limit 1
                     padm block: 15 offered, 15 answered, 0 unanswered, 0 unshaped, 0 clamped; it 94 engine, 0 unanswered, 0 standard; 0.00s engine, 0.00s standard
                     padm blocks: 15 continuous solves (94 it, 0.00s), 14 MIP solves (0.09s)
                     padm block LPs: dive 14 offered, 14 answered, 0 unanswered, 0 unshaped, 0 clamped; standard 1 solves, 0 it
                     bootstrap: 6 loads, 4 cold starts (0 from slack), 0 cold restores, 0 drops
                     recovery: 0 solves restarted from the reached basis, 0 from the entry basis, 0 as a standalone solve
                     standard: 68 solves, 316 it, 0.01s
```

(lseu-0.900000, `-r lp-lp -t 60 -j 1`, from before the work-limited
cleanup solves moved to the engine; the `not taken by rule` and `padm` lines
are from other runs and appear only when they have something to count; the
block now ends with a `built-in simplex: <solves> solves, <it> it` row, and
since 2026-11-25 reads `unanswered` and `standard` where it read `declined`
and `fallback`.)

Per class (`tree`, `probe`, `cleanup`, `face`, `root`, `mip`, `dive`; the root row is the
root LP's re-solves, the dive row the heuristic searches' node LPs,
section 4.2): `offered` (hinted requests
on an LP whose route is on) = `answered` (the engine's result returned) +
`unanswered` (the engine declined; the request is returned without an
answer, section 4.6) +
`unshaped` (not the route's shape) + `clamped` (formerly: a work limit the
route did not take; every route answers work-limited requests now, so the
column stays 0 and is kept for the format); iterations of answered solves, of declined attempts and of the
standard solves of the class's requests no route took; wall seconds. `bootstrap`: engine workspaces built (model
loads, both lanes), engine cold starts from the standard basis or, without
one, from the slack basis (counted apart), `setBasis` misses (cold restores),
structural drops of a loaded workspace. `recovery`: node-route solves whose
first attempt would have declined and that a restart of the engine answered,
from the basis the attempt reached or from the basis the solve started from
(they count as `answered`). `standard`: every other solve of
the solver object's own solve on a route-carrying LP, i.e. an LP that was offered at
least one hinted request (unhinted requests such as the root LP's first
solve and the face LP's first solve, unshaped requests); an LP
never offered one, such as
a heuristic's check LP, contributes nothing. `not taken by rule` breaks the
`unshaped` counts down by class and by the first shape rule the request
failed: `presolve`, `method`, `start` (not warm, node route), `backend`
(the solver object's own solve must run: trace, callback chain, crossed bound, or the
lane could not load the model), `iteration limit` (none left), `time limit`
(none left, or a configured time limit the request does not carry) and
`interrupt` (the flag is already raised). `padm blocks` counts the block
solves of the alternating-direction heuristic, on the thread that runs
them: continuous blocks are solved outside the routes by the standard
solver; a MIP block (a binarized leader) is a solver of its own that takes
the host's node-LP engine controls, and `padm block LPs` repeats, per
class, the route decisions of the LPs inside those MIP solves (they are
part of the class rows too) and every solve of the solver object's own solve inside
them on a backend with an engine: unhinted requests such as a block MIP's
root LP and unshaped ones. LPs a MIP block
solves on worker threads (wall-clock mode with several threads) are in the
class rows only. `built-in simplex`: every solve of the built-in simplex
in the process during the solve, counted where that solver is entered
(`solveLp` in `highs/lp_data/HighsSolve.cpp`), on any solver object: the
solver object's own solve's solves on a route-carrying LP (requests no route takes;
with `bilevel_simplex_solver=beers-lp` a declined request no longer reaches
it, so the row reads 0 wherever every simplex request is routed), the LPs created without
the engine (a heuristic's unrouted LP), the simplex clean-up after an LP
postsolve or after an interior point solve, and the solver objects of
sub-solvers; with their iterations. With `bilevel_simplex_solver=beers-lp`, the interior point
solves of the iteration-limit recovery of a node LP and of the root LP
race's lanes run without that clean-up (`crossover_cleanup` off in the
request): the engine finishes from their crossover basis (the recovery's
re-solve, an engine instance on the lane's thread). An interior point
solve without a
simplex clean-up (the analytic centre) and the LP presolve in front of the
cold route are not simplex solves and are not counted. The ctests
`beers_lp_builtin_simplex_*` require the count recorded in
`beers/check/CMakeLists.txt` (0 on every case) with `beers-lp`, and no
`LP routes` block with `bilevel_simplex_solver=highs`. Counts and iterations
are deterministic in serial runs; seconds are wall time. The tally is
diagnostics only: nothing reads it to decide.

The report parsers of the evaluation repository read `BEERS_LP_NODE_LP`
(attempts / accepted / declined) and the `BEERS_LP_NODE_SPARSE` statuses; the
ctests read `BEERS_LP_NODE_PROBE` and the
`BEERS_LP_NODE_SPARSE` loads.

## 7. Knobs

Three solver options select the engine and switch two of its routes:
`bilevel_simplex_solver`, `bilevel_node_lp_cold_solves` and
`bilevel_node_lp_padm_blocks` (the feature-control table of
[solver_options.md](solver_options.md#feature-controls)); every other
route is on with the engine.
11 environment names act on it besides: 10 engine names (`BEERS_LP_*`) and
the native backend's `BEERS_LP_SLOW_LOG`.
[solver_options.md](solver_options.md#node-lp-engine-beers_lp_) has a row
for each. Every other engine setting is a constant (a `Config`,
`Tolerances` or `BasisFactor` default, or a named constant of the adapter
or the probe route), and the knobs it replaced are in solver_options'
Removed options with their numbers. By kind:

| kind | names | contract |
|---|---|---|
| route controls (options) | `bilevel_simplex_solver` (every route: `beers-lp` / `highs`), `bilevel_node_lp_cold_solves` (the cold route), `bilevel_node_lp_padm_blocks` (the PADM block route) | select the native path (section 1.3); default `beers-lp` and on |
| memory and size bounds | `BEERS_LP_CACHE_MB` (scaled by default), `BEERS_LP_PERTURB_MAX_ROWS` 5000 (a ctest sets it) | sections 2.3, 5.1 |
| diagnostics | `BEERS_LP_NODE_LP_REPORT`, `_TIMERS`, `_SOLVE_LOG`, `_ITLOG`, `_ITLOG_VARS`, `_DRIFT_LOG`, `_PERTURB_LOG`, `_PROBE_LOG`, `BEERS_LP_SLOW_LOG` | print or capture only; never change a result |

The trace variables of the other subsystems that the engine's reports sit
next to (`BEERS_LAMBDA_PROBE_TRACE`, `BEERS_PADM_NODE_TRACE`,
`BEERS_LAMBDA_CLEANUP_TRACE`) are not engine names. The adapter's tick
constants are `kBeersLpTickScale` 0.59, `kBeersLpTickCap` 1.5 and
`kBeersLpTickCapMinIterations` 2000 (section 4.8). The two call-path settings
of the timing recovery round (the `-Bsymbolic-functions` link,
`BEERS_LP_LOOP_STEP`) are build constants, not knobs (section 10).

## 8. Threading

- Each solver object's routes own their route, lane, workspace and
  engines; engine state is never shared between objects, so concurrent
  backends (tree
  workers, probe copies, parallel probe side workers, heuristic copies)
  share no mutable state. `clone()` copies the engine switches, never engine
  state.
- The one object backends share is the engine's immutable LP table of a
  model (section 4.2, dive route): the slot is guarded by a mutex, the
  table is only read, and its memory-tally mark is atomic (each workspace's
  tally counts the table).
- An engine and its checkpoints are used on the thread that owns the
  backend; the epoch sleep and the tally run in the owner's memory check.
- `retainedBytes()` is the one cross-thread read (a relaxed atomic the
  MIP's tree-memory check reads over the workers' LPs).
- `Config::defaults()`, `BeersLpAdapterConfig::get()` and the `Env`
  snapshot are thread-safe static initialisation; `g_timers` is a
  relaxed atomic. Setting the environment after the first backend was
  built has no effect.
- `-j 3 --parallel-tree` runs end at the `-j 1` objective with engine
  answers on every worker's backend (`beers_general20-20-20-20-20-2_j3_engine`).

## 9. MIP-side changes shipped with the engine

These changes are not engine code but ride in the same series; their
contracts are in the documents named.

  - campaign `b625180db` (2026-11-15, against `34249b18b`): the seven
    cells that never evict return to 512 MiB (OR30x100 _5 / _6 / _7 / _9
    1016-1062 -> 548-578 MB, sento1-50 1062 -> 555, pb6-50 799 -> 532;
    about 3.3 GB less across the lungo run) with their B&B gains of the
    same campaign untouched; the evicting cells keep the 1024 MiB cap;
    pg5_34, the eviction gate's watch, unchanged (gap 2.95 -> 2.96 %, nodes -2 %).
- **Node queue** (`HighsNodeQueue`): the per-column (bound value, node) keys
  are unordered vectors with a bound on the value at the prune end and the
  exact key at the other, and every domain-stack entry carries
  superseded / branch-in-chain bits so `getReducedDomainChangeStack` reads
  them sequentially (2026-10-30: B&B 0.917 on ten instances, nw04 0.734, trees
  identical). No query of the keys needs order; `estimatedBytes` keeps its
  72 B per change, so `mip_max_tree_memory` stops at the same queue.
  `HighsNameHash::clear()` leaves an empty map alone (2026-10-25). The per-round
  global-bound deduction (`pruneInfeasibleNodes`) looks only at the sides of
  one open node (a side with a key of every open node is one of them, since
  queued stacks hold one change per side) and asks a side whose extreme key
  was erased first for a key at the global bound, from a kept position; the
  extreme is rescanned only when it tightens the bound (2026-11-14: pg5_34_50_50
  2.8 Mcycles -> 32 kcycles per round, B&B 1.26x, trees identical).
- **Probe propagation** (`HighsDomain`): the relative-range skip, the
  both-sides scan and the one-infinity pre-test (2026-10-24, 2026-10-25; constants since
  the landing cleanup retired their kill switches), all bitwise
  ([lambda_probe_propagation.md](lambda_probe_propagation.md)).
- **λ-cleanup passes** (incremental pair pass, extraction in place, the
  row-side update over changed rows; 2026-10-25) and its trace capture
  ([lambda_cleanup.md](lambda_cleanup.md)).
- **Relaxation** (`resolveLp`): the objective sums only the nonzero-cost
  columns (exact while the high part is finite), the fractional-column
  table is built at the first fractional column (2026-10-25), the integral-column
  scan tests the cheap conditions first (2026-10-25);
  `computeBasicDegenerateDuals` collects candidates before taking mutable
  access (2026-10-25).

## 10. Invariants and the tests that pin them

| invariant | test |
|---|---|
| repairs and refusals agree with native controls (bootstrap, cached parents, snapshots, crossed bounds, structural edits, sticky and request iteration caps, fixed-variable releases, hints, raw access), cache tiers, the neutral route surface, the parent start (`parentStartWrongSign`), the kept-budget growth rule (`keptBudgetGrowth`), maximize models on the node route and the cleanup lane against native (`cleanupMaximize`), the reads after a solve without the cleanup hint that follows a lane answer with no edit in between, answered by the node route and by the solver object (`cleanupThenOtherSolve`), cost, column and coefficient edits on node-route LPs in mixed sequences against native and a cold engine solve of the edited model, no drop, a restored state from before a cost edit at the current costs (`columnAndCostEdits`), the engine's own starts: first solves from the slack basis on the 27 check LPs of the agreement test against native (`firstSolveWithoutBasis`), a model reload (`restartReload`), the start after a decline (`reseedAfterDecline`), a primal tolerance tightened for one solve and restored without a drop, with the answer readable after the restore, and the answer of the node route and of the cleanup lane readable after a dual tolerance change until the next solve drops and reloads the engines (`tightenedSolve`) | `beers_unit_lp_node_lp` (`beers-test-lp-node-lp`) |
| minor LU, epochs, marks, restores, the epoch pool, hyper-sparse vs dense paths (backward difference <= 2e-14, forward <= 1e-13 max(1, kappa_est)) | `beers_unit_lp_factor`, `beers_unit_lp_factor_traces_{traces,compact,ft}` |
| dual simplex contract: certificates (`testFarkasWithinTolerance`, `testToleranceEdges`, `testInfeasibleAtTolerance`: absolute and certified rule), row-wise exports bitwise (`testExportRowwiseBitwise`, 1350 forced exports with c_j = -0 entries), checkpoint round trips after cost edits and in the row-event fuzz, limits and sense (`testMaximizeTwin`: maximize against its negated twin bit for bit and against native's duals; `testInterruptStatus`; `testIterationCap`: the engine's cap through the `testIterationCap` hook, dual loop and primal phase 2; `testTimeLimitOverrun`: a 0.1 s limit on a 150 x 20000 dense LP), column and coefficient edits (`testColumnEdits`: a solved basis carried onto the edited model and solved from with kPrimalIfFeasible, against a cold solve and native; a deleted basic column repaired by `replacementLogicals` installs without a singular column), the primal tolerance changed in place on a state and across checkpoints (`testPrimalToleranceInPlace`), the dual phase 1 of a warm re-solve after new costs for every column (`testWarmCostEditPhase1`: the dumped PADM block LP of mushroom-best_0_100, `lp_dumps/padm-block-mushroom-best_0_100.blpd`, Optimal at the solver object's objective within 1.5 times its iterations), the singleton crash of a zero-cost LP (`testSingletonCrash`: the swaps, the iterations left, no crash with a cost) | `beers_unit_lp_dual_simplex`, `beers_unit_lp_dual_simplex_workload` |
| primal simplex from any basis (`Method::kPrimal`, primal phase 1): 240 generated LPs (feasible, infeasible, unbounded; every bound type, degenerate, scaled, both senses) from the slack basis, a random basis and warm after bound edits against the native dual and primal simplex, with independent KKT, Farkas and primal-ray checks; targeted cases (infeasible slack basis, given infeasible basis, degenerate end, free columns, equality rows, infeasible, unbounded after phase 1, `kPrimalIfFeasible`, limits inside phase 1 and their continuation); gas11 by kPrimal in the solver object's configuration answered Unbounded by the tolerance claim with an independently checked ray, and its controls (tolerance claim off, recovery off: `unproven_unbounded`, no ray); a 3000 x 4000 LP by kPrimal and kDual | `beers_unit_lp_primal` |
| no incremental verification accepts what the full pass rejects (cross-check on synthetic sequences and the fixture trace) | `beers_unit_lp_verify_cache`, `_fixture` |
| no engine state shared across threads | `beers_unit_lp_threads` |
| cold route: the reduction service of the solver object alone (a smaller minimisation with the LP's optimal value; its optimal basis postsolves to a basis the original LP needs next to no pivot from; no solver state touched); cold solves with presolve on the check LPs against the solver object's own solve (status, objective to 1e-9, a basis with m basic variables, activities within the row bounds, factor rows, a warm re-solve after a bound edit); a maximisation against its minimisation twin, duals in the model's sense; infeasible LPs with a Farkas ray that proves, with and without presolve; an unbounded LP answered with a feasible point, with and without presolve; an iteration limit inside the reduced LP answered without a basis and readable through `currentSolveState`; a primal request answered by the dual simplex's solve; a request on an LP that holds a basis refused by the start rule; the root route continuing on the cold solve's state without a second load; declines by fault injection (a failed reduced solve answered from the slack basis; a failed clean-up answered by the solver object's own solve from the postsolved basis; a failed solve from slack handed over whole; the tally by stage and reason) | `beers_unit_lp_cold_route` (`beers-test-lp-cold-route`) |
| dive route: copies agree with the solver object's own solve; a copy on the shared table solves bitwise as a copy that loaded the model; no sharing after a cost edit or a row event; a work limit or deadline that binds ends at the work-limit status with the charged work within 1.1 x the limit, and the solve continues to the optimum; six copies on six threads on one table reproduce their serial traces bitwise | `beers_unit_lp_node_lp` cases `diveRoute`, `diveWorkCap`, `diveCopiesThreads` |
| dive route: the reference optimum, answering dive node LPs under their work deadline on shared tables; at three threads in wall-clock mode (PADM on) | `beers_lp_dives_{bmilplib_110_10,bmilplib_410_8,miplp_bmilplib_110_10,j3_rndgraph-25_1-3-3_002}` |
| cleanup lane under a work limit or deadline: a limit that binds ends at the work-limit status with the charged work within 1.1 x the limit, a valid basis and no standard solve; the next lane solve continues warm to the optimum; a work-limited tree request stops as the dive request does | `beers_unit_lp_node_lp` cases `cleanupWorkCap`, `diveWorkCap` |
| PADM's MIP blocks take the host's simplex solver controls: their LPs are all attempted by the engine by default, none at all with `bilevel_simplex_solver=highs` | `beers_lp_padm_blocks_rndgraph-25_1-3-3_002` |
| reproducible real-data coverage: a native node-LP trace of `bmilplib_110_10` captured at test time, converted by `beers-lp-trace-bases`, with its `.pinopt` sidecar; a missing fixture or zero tested bases fails | `beers_lp_fixture_*` (`BEERS_TEST_LP_FIXTURE_REQUIRED=1`) |
| probe route, rebase, idle fixings, guard verdicts, value gate and cap-out miss run | `beers_lp_probe_*` |
| both simplex solvers (`beers-lp`, `highs`) prove the same status and objective (and the reference optimum), the `beers-lp` arm answering node LPs on the engine | `beers_lp_simplex_highs_matched_*` |
| ordinary MIPs: the reference optimum by default (integer-tree and dive routes) and with `bilevel_node_lp_cold_solves=off`, and the stored trees with `bilevel_simplex_solver=highs` | `beers_plain_mip_identity` (5 MIPs, counts of the in-tree LP side on x86-64 Linux) |
| parallel tree with engines on every worker | `beers_general20-20-20-20-20-2_j3_engine` |
| face lane start rule and iteration fallback | `beers_face_lane_start`, `beers_face_iteration_fallback` |

At the landing form of PR #49 (2026-11-13) every ctest mode was run three
ways: default, with the engine switched off by environment for the whole
suite, and the node branching point (179 tests, all passing in each mode).
Neither environment switch exists now: the simplex solver is the option
`bilevel_simplex_solver` and the node point is
`--highs-option mip_complementarity_branching_point=node`, and an option
cannot be set for the whole suite from the environment.

Platform notes:

- Probe decisions follow the LP pivot path, which moves with last-bit
  differences (an x86-64 build with FMA contraction reproduces the macOS
  ARM64 counts), so the probe tests compare against the same binary.
- The real-trace and workload cases of the unit tests read machine-local
  traces (`BEERS_TEST_LP_TRACE_DIR`, `BEERS_TEST_LP_WORKLOAD_DIR`) and print
  `OPTIONAL ... skipped` without them; the fixture chain is the
  reproducible coverage.
- The bench tools (`beers-lp-bench`, `beers-lp-cleanup-replay`) pin CPUs only on
  Linux and use `beers/check/lp_bench_platform.h` for the cycle counter.
- The library's forced Apple unity build (batch 8) is exercised on Linux
  with `-DCMAKE_UNITY_BUILD=ON -DCMAKE_UNITY_BUILD_BATCH_SIZE=8`.
- `highs/CMakeLists.txt` links the shared `highs` target with
  `-Wl,-Bsymbolic-functions` (Linux, GNU / Clang only): the library's own
  function references bind at link time, so the engine and adapter calls
  across translation units (`IndexedVector::clear`, `BasisFactor::solveRow`,
  ...) are direct instead of PLT hops (0 `beers::lp` PLT call sites, every
  export kept, data keeps default binding). It applies to all of libhighs,
  changes the call path only, and is bitwise on the identity panels; with
  the inlined loop steps it is worth B&B 0.991 (2026-11-13, 36 cell-seeds; the
  flag alone 0.997). Protected visibility does not link with GNU ld 2.34
  under LTO and hidden visibility cannot cover the symbols the tests import
  ([measured_negatives.md](measured_negatives.md#call-path-cost-of-the-engine-split-2026-11-13)).
  Meson, Bazel, macOS (two-level namespace) and static builds do not set it.
- Meson, Bazel and MSVC builds of the series are not verified.
