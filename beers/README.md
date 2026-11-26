# `beers` — Beers, the bilevel solver

This directory is Beers, the LP-LP bilevel solver that uses HiGHS. Its bodies
compile into `libhighs` (so a change here can break a plain `highs` build, even though it
cannot change a plain LP or MIP *solve*), and the driver is `beers/app/RunBeers.cpp`. The
complementarity machinery it depends on lives in the fork's own MIP layer — see
[Where the rest of the solver lives](#where-the-rest-of-the-solver-lives).

New here? Open [`docs/architecture_flow.html`](docs/architecture_flow.html) first — the flow
through the solver, every step tagged custom / vanilla HiGHS / extended, details a click away.
[`../README.md`](../README.md) is the repository's README: what the solver does, how to
build and run it. [`../UPSTREAM_DIFF.md`](../UPSTREAM_DIFF.md) states this fork's
relationship to upstream. This file is the map of *this* directory: one line per module, so you
can find the code that owns a given concern.

---

## The 60-second version

Given a bilevel problem — the leader minimizes `c'x + d'y` subject to `Ax + By ≥ a`, where
`y` must be optimal for the follower's LP `min { f'y : Cx + Dy ≤ b, ly ≤ y ≤ uy }` — the
solver replaces follower optimality by its KKT conditions and hands the resulting
single-level model to HiGHS.

The KKT system is linear except for **complementarity**: for each follower row,
`λ_i · (b_i − C_i x − D_i y) = 0`. Rather than linearizing that with binary indicators and
big-M constants, the solver **registers each condition as a pair on the model** and lets the
fork's branch-and-bound enforce it: one child forces the primal side to zero, the other
forces the dual to zero. No binaries, no big-M, no M-dependent numerics.

With `k` registered pairs the tree is worst-case `2^k`, so the currency of every reduction
here is **pairs eliminated (Δk)**, not rows and columns removed.

## Pipeline

```
  .mps.gz + .aux
        │
        ▼
  instance_loader ──► InstanceData        data/instance_loader.h
        │                                 data/aux_file_parser.h
        ▼
  LLPresolve  +  ULPresolve               core/ll_presolve.h
    (bilevel-model presolve: exploits     core/ul_presolve.h
     follower optimality — pins bounds,
     skips pairs; never shrinks)
        │
        ▼
  KktReformulation::build_model           core/kkt_reformulation.h
    (KKT rows, dual columns, λ bounds,    data/model_builder.h
     pair registration, SD block)
        │
        ▼
  Solver::solve               core/solver.h
        │
        ▼
  Highs::run()  ──►  the fork's MIP stack
    complementarity presolve / branching / cuts / heuristics
        │
        ▼
  SolutionHandler                          data/solution_handler.h
```

---

## `core/` — reformulation, presolve, heuristics

| Module | What it owns |
|---|---|
| **`kkt_reformulation.h`** | The centre of the solver. Builds the KKT LP relaxation from the instance, derives the dual-column facts the dual block is created with, registers the complementarity pairs, owns the SD template, and owns the solve: `run_mip()` is what reaches `Highs::run()`. Start here. |
| `solver.h` | Thin driver (`Solver::solve`): sequences the phases, owns option plumbing and phase timing, and calls `kkt_reformulation`'s `run_mip()`. Holds no model state of its own. |
| `options.hpp` | Solver options struct (CLI-facing). |
| `status_codes.hpp` | Exit statuses. |
| `time_traits.hpp` | Clock traits used by the time budgets. |
| **Presolve** | |
| `ll_presolve.h` | Lower-level (follower) presolve: duality fixing, follower-row FBBT, the elastic chain, dominated bounds and empty-D duals. The reduction layer stock HiGHS presolve cannot reproduce, because it exploits *follower optimality*. Results land in the dual-facts table, not on a built model. Spec: [`docs/ll_presolve_spec.md`](docs/ll_presolve_spec.md). |
| `ul_presolve.h` | Leader-side dual fixing for columns fully decoupled from the follower — the one reduction generic presolve must forgo under complementarity. |
| **λ bounds** | |
| `lambda_bound_derivation.h` | Closed-form upper bounds on follower row duals. |
| `lambda_bound_oracle.hpp` | The single place that answers "what is the tightest *certified* λ upper bound", so callers cannot disagree. |
| **Strong duality (SD)** | |
| `dual_bound_provider.h` | Generic interface the SD machinery queries for dual bounds. |
| `gated_network_structure.h` | Structural fingerprint detecting the "gated network" shape (network interdiction), which unlocks the capacity-bound cuts. |
| `strategy_cuts.h` | Strategy-value root cuts for that gated-network structure. |
| **Heuristics** | |
| `kkt_heuristics.h` | Orchestration behind the solver-driven heuristic hook: the engine chain and its budget, node re-fires, candidate injection and certification, reporting. See [`docs/heuristics.md`](docs/heuristics.md). |
| `bilevel_greedy.h` | Follower-response heuristic. For a fixed leader `x`, solve the true follower LP; `(x, y(x))` is bilevel feasible *by construction*. |
| `bilevel_rounding.h` | LP-point rounding: decode a side per pair, round integers, re-solve. A feasible polish is an *exact* bilevel point. |
| `dual_vertex_search.h` | Dual-vertex search (`bilevel_dvs_seeded`): walks the vertices of the follower's dual polyhedron, each giving a pinned KKT LP whose optimum is bilevel feasible, so a simplex pivot there is the coordinated two-pair move single flips cannot make. |
| `heuristic_manager.h` | Owns every piece of root/node heuristic state, so the reformulation keeps none. |
| `bilevel_heuristic.h` | **Public interface for user-defined heuristics**: derive from `BilevelHeuristic`, register with `Solver::add_heuristic` before `solve()`. A read-only call-scoped context (instance with minimize-convention helpers, KKT layout, LP seeds, search state, budget, `follower_response`) and a sink whose every submission goes through the solver's certification gate. Root slots `kFirst`/`kLast`, node dispatch, own per-call cap. `Options::builtin_root_heuristics(false)` (`--no-builtin-root-heur`) leaves only user and HiGHS heuristics at the root. Guide: [`docs/heuristics.md`](docs/heuristics.md#user-defined-heuristics-issue-3-2026-10); example: [`examples/bilevel_user_heuristic.cpp`](examples/bilevel_user_heuristic.cpp). |
| `sd_exact_row.h` | The pure leaves of the SD-exact machinery (implied-binary leader ⇒ exact strong-duality row, no pairs). |
| `root_primal.hpp` | Configuration of the root primal stack that DVS and complementarity RINS run under. |
| `det_effort.hpp` | Deterministic effort accounting (`BEERS_DETERMINISTIC`, default on): budgets denominated in simplex ticks rather than wall clock. Also included by the MIP layer. |

## `data/` — instance representation and model construction

| Module | What it owns |
|---|---|
| `instance_loader.h` | Loads MPS + `.aux` straight into `InstanceData`. Normalizes follower `≥` rows to `≤` (every downstream sign test assumes this). |
| `aux_file_parser.h` | `.aux` parsing — the MibS/BOBILib convention naming the follower's rows, columns and objective. |
| `instance_data.h` | The bilevel instance struct. Note `dl` (follower objective) is stored in **maximize** convention. |
| `model_builder.h` | Builds the HPR and the lower-level dual/KKT blocks. |
| `highs_model_ops.h` | Free functions over a fork-native `Highs`/`HighsLp` — the layer that replaced the old wrapper facade. |
| `aux_lp.h` | The auxiliary LPs, each on its own solver object (`BeersObjectLp`, `beers/lp_iface/`): the preset (`aux_lp_settings`, `make_aux_lp`), the block LPs of PADM (`make_lp_from`), the `hgs_*` edit mirrors and the LP outcome mapping; see [simplex_interface.md, LPs on their solver objects](docs/simplex_interface.md#lps-on-their-solver-objects). |
| `ll_row_view.hpp` | Shared per-follower-row view of the `C` (leader) and `D` (follower) blocks. |
| `solution_handler.h` | Solution extraction, reporting, and writing. |
| `model_sanity_checker.hpp` | Structural checks on the built model. |
| `sparse_matrix.hpp` · `sparse_vector.hpp` · `variable_vector.hpp` | Small container types used by the builder. |
| `hgs_options.hpp` · `solver_parameters.hpp` | Option structs and parameter names. |
| `dual_column_facts.hpp` | The per-dual-column facts table (bounds, each upper bound's validity class and source) that the bilevel presolve fills and the dual block is created from. |
| `log_layout.hpp` | The report block/row layout shared by every phase's output; also used by the MIP layer's reports. |
| `env_flag.hpp` | The one parser for boolean `BEERS_*` environment gates. **Included from `highs/mip/`, `highs/presolve/` and `highs/lp_data/`** — moving or renaming it breaks the plain `highs` build. |
| `file_handling.hpp` · `default_exception.hpp` · `pbc.hpp` · `mip_solver_exit_codes.hpp` | Paths, exceptions, contract macros, normalized exit codes. |

## `padm/` — the penalty alternating direction heuristic

| Module | What it owns |
|---|---|
| `padm_reformulation.h` | Builds the two alternating (primal / dual) blocks from the shared instance. |
| `padm_block.h` | One block: its model, edits and solves. A continuous linear block runs on the LP interface, a MIP or QP block in a solver object. |
| `padm_heuristic.h` | The PADM solve loop: alternate, update penalties, run improvement rounds. |
| `options.hpp` | PADM configuration. |
| `default_terminator.hpp` | Termination criteria (tick and wall budgets). |
| `status_codes.hpp` | PADM exit codes. |

> **Attribution.** All of `padm/` carries Martin Schmidt as `@author`, and
> `padm_heuristic.cpp` returns `"(c) Martin Schmidt, Thomas Kleinert"` as its citation
> string. He is credited in 22 files in this tree in total — `padm/` and much of `data/`,
> including `instance_loader`, `model_builder`, `solution_handler` and the container types.
> `AUTHORS` lists only upstream's five authors; see `../../UPSTREAM_DIFF.md`.

---

## Where the rest of the solver lives

The complementarity machinery sits in the fork's own MIP-layer units under `mip/` and
`lp_iface/` here, and in the fork's patches to HiGHS files under `highs/`. If you are
looking for it, it is here:

| Concern | Files |
|---|---|
| **The annotations** that carry bilevel structure into the solver | `highs/lp_data/HighsLp.h` — `HighsBilevelAnnotations` |
| **Complementarity presolve** | `highs/presolve/HPresolve.cpp` — the `compl*` routines |
| **Propagation and row-active branching** | `highs/mip/HighsDomain.{h,cpp}`, `HighsDomainChange.h` |
| **Pair branching** | `beers/mip/HighsComplementarityBranching.{h,cpp}` — the engine step, the `ComplementarityBranchingPolicy` registry and the `ComplementarityBranchingPointStrategy` registry (`node` / `face` / `auto`, option `mip_complementarity_branching_point`; how to add either: [`docs/branching_policies.md`](docs/branching_policies.md)); `HighsSearch.cpp` only calls it; the face LP is `HighsLpRelaxation::faceCanonicalPoint` |
| **Cuts** | `beers/mip/HighsComplementarityCuts`, `HighsSdCapBoundCuts`, `HighsSdRootAggregate`, `HighsCutSafety`, `HighsCutSense` |
| **Node relaxation** of the tree search (what solves a node; how to plug in your own) | `beers/node/` — see [`docs/node_relaxation.md`](docs/node_relaxation.md) |
| **Dual degeneracy** | `beers/mip/HighsLambdaCleanup.{h,cpp}` |
| **Pair remapping across presolve** | `highs/mip/HighsMipSolverData.cpp` — `remap*` |
| **LP / simplex groundwork** | see [`docs/lp_groundwork.md`](docs/lp_groundwork.md) |
| **LPs on their solver objects** (every LP of the MIP and bilevel layers) | `beers/lp_iface/` — `BeersObjectLp` (the per-solve recipe: set-up and restore, refusals, status mapping, work clocks, checked loads and adds, basis in the tree's form, the engine's factory registration), `LpSolverTypes.h` (the neutral request, result and basis types, request hints), `LpRequestDump` (the `BEERS_LP_DUMP` request dumps, replayed by `beers/check/BeersLpReplay.cpp`, [`docs/lp_request_dump.md`](docs/lp_request_dump.md)); see [`docs/simplex_interface.md`](docs/simplex_interface.md#lps-on-their-solver-objects) |
| **Independent node-LP engine** (the simplex solver of the solver objects) | `beers/lp_iface/BeersSimplex.{h,cpp}` (the engine implementation of the solver object's simplex solver) and `beers/lp_iface/BeersLpRoutes.{h,cpp}` (the engine's routes over the object: routing, the unanswered contract, edit forwarding) with their private units `BeersLpRoute` (node route, bootstrap, accounting), `BeersLpRoutesReport.cpp` (report lines), `LpRouteTally` (solving-report tally), `BeersLpNodeState.h` (one engine state), `BeersLpStartStore` (checkpoint cache, kept starts), `BeersLpCleanupLane` (cleanup lane), `BeersLpEditLog.h`, and `beers/lp/` for the engine: `Config` (settings), `Engine` (workspace, checkpoints), `DualSimplex` (dual / primal simplex, certificates), `BasisFactor` (+ `Compact`, `Ft`, `Layout` units) + `MinorFactor` + `MinorUpdate` + `EtaFile` (LU, PFI and Forrest-Tomlin updates), `SolvePathModel.h` (the triangular-solve path model both factor files share), `RatioTest`, `LpData` (scaled model), `DualState`, `IndexedVector`, `Tolerances.h`, `ExactSign.h`, `Decline.h`, `Timers.h`; see [`docs/beers_lp.md`](docs/beers_lp.md) and the engine design [`docs/beers_lp_design.md`](docs/beers_lp_design.md) |
| **Driver presets** | `beers/app/presets.{h,cpp}` (`--preset literature`; documented in [`docs/solver_options.md`](docs/solver_options.md)) |

---

## Documentation index

Reference material — read these before changing the corresponding subsystem.

**Specifications and contracts** — normative; changing the code means changing these.

| Doc | Covers |
|---|---|
| [`ll_presolve_spec.md`](docs/ll_presolve_spec.md) | Lower-level presolve rules C1–C4, sign conventions, the regime rule |
| [`presolve_raw_index_contract.md`](docs/presolve_raw_index_contract.md) | **Read before touching `HPresolve.cpp`.** How each annotation channel survives presolve |
| [`solver_options.md`](docs/solver_options.md) | Every CLI flag and environment variable, with defaults and measured evidence |
| [`implementation_details.md`](docs/implementation_details.md) | The two pair kinds, row-active branching, and its correctness guards |
| [`branching_policies.md`](docs/branching_policies.md) | How to add a complementarity branching rule, worked through on "smallest index first" |
| [`node_relaxation.md`](docs/node_relaxation.md) | How to write, register and select your own relaxation of a tree node, and the search rules that keep a weaker one correct |

**Subsystem design**

| Doc | Covers |
|---|---|
| [`intersection_cuts.md`](docs/intersection_cuts.md) | Balas intersection cuts for complementarity pairs |
| [`sd_architecture.md`](docs/sd_architecture.md) · [`sd_aggregation.md`](docs/sd_aggregation.md) | The SD root design and why it has this shape; the aggregation's measurement history |
| [`sd_capacity_bound.md`](docs/sd_capacity_bound.md) · [`sd_row_sparsification.md`](docs/sd_row_sparsification.md) | The network capacity bound; sparsifying the delivered rows |
| [`sd_lazy_modes.md`](docs/sd_lazy_modes.md) | Historical: the deleted in-tree SD separator's modes |
| [`expression_pairs_design.md`](docs/expression_pairs_design.md) | Expression-pair representation |
| [`lambda_bound_tightening.md`](docs/lambda_bound_tightening.md) · [`lambda_cleanup.md`](docs/lambda_cleanup.md) | Finite λ bounds; canonical duals for branching |
| [`heuristics.md`](docs/heuristics.md) | The heuristic portfolio and its scheduling; how to add your own (user-defined heuristics) |
| [`user_heuristics_plan.md`](docs/user_heuristics_plan.md) | Design record of the user-defined heuristics interface (issue #3): slots, budget, candidate routes, and the built-in root switch |
| [`compl_probe.md`](docs/compl_probe.md) · [`block_structure_probing.md`](docs/block_structure_probing.md) | Complementarity probing |
| [`propagation_hardening.md`](docs/propagation_hardening.md) | Propagation soundness work (the longest doc here) |
| [`lp_groundwork.md`](docs/lp_groundwork.md) | Fork changes below the MIP layer other than the LP solver's: tick counter, debug gate, cut lifetime, build flag, MPS reader |
| [`simplex_interface.md`](docs/simplex_interface.md) | The simplex interface inside the `Highs` object: methods, ownership, what is routed through it; the LPs on their solver objects (`BeersObjectLp`: per-solve recipe, clocks, refusals, status mapping) |
| [`untuned_lp_side.md`](docs/untuned_lp_side.md) | The in-tree HiGHS LP solver: pristine 1.15.1 plus work counters, correctness fixes and bilevel code; the pristine agreement check |
| [`beers_lp.md`](docs/beers_lp.md) | Node-LP engine behind the solver objects (the default simplex solver, `bilevel_simplex_solver=beers-lp`; `-o bilevel_simplex_solver=highs`, shorthand `--simplex highs`, selects the built-in HiGHS simplex and disables every route): architecture and file map, design choices with their evidence, adapter routes, kept starts and memory bounds, report lines, knobs, threading, invariants and tests |
| [`beers_lp_design.md`](docs/beers_lp_design.md) | Contract of the Beers LP sparse dual simplex: result statuses, LP form, minor LU, updates and epochs, dual iteration, shifts, phase 1, certificates, edits, checkpoints, memory accounting, engine files |
| [`beers_lp_completion.md`](docs/beers_lp_completion.md) | Status of the 2026-10-22 audit of `feat/pin-node-lp` (done / open per item, open limitations) and the record of every whole-solver campaign |
| [`node_lp_performance_plan.md`](docs/node_lp_performance_plan.md) | Record of removed code: capture/replay measurements, incremental node-LP specialization inside the former tuned simplex, and the decision about a separate backend |
| [`node_lp_trace.md`](docs/node_lp_trace.md) | Record of the former tuned-simplex capture/replay instrument (removed with the tuning) |
| [`node_lp_reconstruction.md`](docs/node_lp_reconstruction.md) | Record of removed code: native reconstruction attribution and guarded cutoff/proof shortcuts |
| [`node_lp_dual_row_price.md`](docs/node_lp_dual_row_price.md) | Record of removed code: bitwise-identical ordered row PRICE in `computeDual` and its density switch |
| [`node_lp_ar_position_update.md`](docs/node_lp_ar_position_update.md) | Record of removed code: bitwise-identical per-pivot row-matrix partition update through entry-to-slot maps |
| [`lambda_probe_propagation.md`](docs/lambda_probe_propagation.md) | Where the lambda-side probe spends its propagation time; trajectory-identical row pre-test, fused capacity threshold and dual-first candidate scan |
| [`node_lp_persistence.md`](docs/node_lp_persistence.md) | Record of removed code: persistent factor/basic-value/row storage, guarded experiments and integration validation |
| [`node_lp_dse_ftran.md`](docs/node_lp_dse_ftran.md) | Record of removed code: DSE-only FTRAN output-index reuse, its exactness contract and local measurements |
| [`node_lp_fast_lanes.md`](docs/node_lp_fast_lanes.md) | Record of removed code: the warm node-LP re-solve lane |
| [`determinism.md`](docs/determinism.md) · [`parallel_tree_search.md`](docs/parallel_tree_search.md) | Reproducibility; parallel search |
| [`root_lp_racing.md`](docs/root_lp_racing.md) | The root LP's solver choice |
| [`restart_policy.md`](docs/restart_policy.md) · [`separation_model_presolve.md`](docs/separation_model_presolve.md) | Restarts; separation-model presolve |

**Research record** — analysis and history, not normative.

| Doc | Covers |
|---|---|
| [`presolve_paper_analysis.md`](docs/presolve_paper_analysis.md) | Mapping of Kleinert–Manns–Schmidt–Weninger (EJCO 2021) onto this solver |
| [`presolve_vs_cplex.md`](docs/presolve_vs_cplex.md) | Measured presolve standing |
| [`measured_negatives.md`](docs/measured_negatives.md) | **What has already been tried and measured worse, inert, or unsound** — plus the measurement methodology that keeps a sweep from producing a false conclusion |
| [`misc.md`](docs/misc.md) · [`dense_kernel.md`](docs/dense_kernel.md) · [`bilevel_internalization_plan.md`](docs/bilevel_internalization_plan.md) | Assorted notes; a removed experiment; the internalization history |
| [`presolve_ownership_brief.md`](docs/presolve_ownership_brief.md) · [`heuristics_rework_brief.md`](docs/heuristics_rework_brief.md) · [`local_cut_rework_brief.md`](docs/local_cut_rework_brief.md) | Records of the three largest reworks: what moved where, and why |
| [`root_heuristic_pass_brief.md`](docs/root_heuristic_pass_brief.md) | Done: giving the root heuristic pass a shape -- the brief, and `RootHeuristicPass` is what came out |

> **A note on how these are written.** Most docs are development records: they carry measured
> results, and they record *negative* results deliberately. Before proposing a change, read
> [`measured_negatives.md`](docs/measured_negatives.md) and the "Documented negatives" notes in
> `solver_options.md` — several obvious-looking improvements are already-measured losses, and a
> few are measured *unsound*.

---

## Building and running

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # BUILD_BEERS defaults ON
cmake --build build -j
./build/bin/beers -i path/to/instance -t 300
```

The instance path is given **without** file extension; the solver reads
`<path>.mps.gz` and `<path>.aux`.

CMake is the only supported build system in this fork. The inherited Bazel and Meson
builds have been removed.

```bash
ctest --test-dir build -R beers        # the bilevel test cases
```

Tests live in [`check`](check), every case named `beers_*`:

- **Unit-test binaries**, among them `TestUserHeuristics` (user-defined heuristics: registration
  order and slots, node dispatch, the per-call cap, exception isolation, accepted / rejected /
  invalid candidates, an unchanged built-in log with no-op registrations; `beers_user_heur_*`),
  `TestLLPresolve` (the presolve sign conventions and rules C1.b
  through C1.e, plus `ULPresolve`), `TestSdBound` (strong duality and M-validity on two real
  gated-network instances), `TestSdCertRefusal` (five near-miss variants that must make the
  binarization certificate *refuse*), `TestSdBruteForce`, `TestCutValidity` (cuts checked
  against verified bilevel-feasible points, with a vacuity guard),
  `TestSdRootAggDelivery`, and `TestComplementarityBranching` (the branching-policy
  registry, the built-in rules, the engine's candidate contract and the branching-point
  strategies).
- **Beers LP tests** — `TestBeersLpNodeLp` (routes at the seam, neutral route surface, fallback
  accounting), `TestBeersLpDualSimplex`, `TestBeersLpFactor`, `TestBeersLpThreads`; the fixture cases
  read a pre-captured fixture directory (CMake `BEERS_LP_FIXTURE_SOURCE`; not registered
  without it); the probe tests (`beers_lp_probe_*`) require proven optima and the route's
  trace lines. The bench tool `BeersLpCleanupReplay` takes CPU pinning and cycle
  counters from `beers/check/lp_bench_platform.h` (Linux / x86-64 / AArch64 guards).
- **End-to-end solves** against `reference_optima.txt` — 21 instances: 10 from four benchmark
  families (interdiction, network interdiction, pure-integer, mixed-integer) and 11 hand-built
  synthetic ones whose optima are *derived* in the test's own comments. Plus malformed `.aux`
  files that must be refused rather than silently reinterpreted.
- **Off-arms.** Most reductions run a second time with their gate off (`_llpoff`, `_sdoff`,
  `_classicgate`, `rootprimal_off`), so a reduction is proven to change no optimum rather than
  merely to not crash. Several arms also `--require` a log pattern, so they cannot pass
  vacuously if the feature silently stops running.

## Conventions worth knowing before you write code

- **Follower rows are internally `≤`.** The loader negates `≥` rows. Every sign test taken
  from the literature must be flipped accordingly.
- **The follower objective `dl` is stored in maximize convention.** Duality-fixing signs are
  the mirror of the paper's minimize-convention statements. Pinned by
  `beers/check/TestLLPresolve.cpp`.
- **Bilevel presolve never shrinks the instance.** Reductions pin bounds and skip pair
  registration only, so every downstream index formula stays valid and no bilevel postsolve
  exists.
- **Leader rows never enter a follower certificate** (the regime rule). Leader variable
  *boxes* are admissible; leader *rows* are not.
- **Configuration is mostly environment variables.** Around two hundred, documented in
  `solver_options.md`. They are read through `env_flag.hpp`; a misspelled name is silently
  ignored, so check the spelling against the doc when a flag appears to do nothing.
