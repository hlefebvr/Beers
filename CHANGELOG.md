# Changelog

Notable changes to Beers. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions are the
`beers-vX.Y.Z` tags.

Every pull request into `develop` adds one line under `Unreleased`, in the
group that fits (`Added`, `Changed`, `Fixed`, `Removed`). A release renames
`Unreleased` to its tag and date, `## beers-vX.Y.Z - YYYY-MM-DD`; see
[RELEASING.md](RELEASING.md). The project website shows each released
section as the release's notes.

The first release, `beers-v0.1.0`, lists the notable changes merged since
2026-11-18, one line per pull request; earlier history is in git.

## Unreleased

### Added

- The test `beers_layers` (`beers/check/check_layers.py`) checks the
  include edges between the directories of `beers/` against a table in
  layer order, with the back edges of today listed one by one; that
  `beers/lp` includes only itself and the standard library; that
  `beers/lp` and the neutral units of `beers/lp_iface` name nothing of
  the built-in solver; and that the `beers/util` headers include only the
  standard library and two vendored leaf headers.
- On a terminal, the banner opens with a cheers emoji (🍻); piped output
  is unchanged.
- Unit tests of the gated network structure detector
  (`beers_unit_gated_network_structure`: one hand-built model per accepted
  structure and per refusal condition) and of the complementarity probe's
  decision-value gate (`beers_unit_probe_value_gate`), whose verdict on a
  base re-solve is a pure function, `beers::mip::probeValueVerdict` (#494).
- On the upstream ports branch, `beers/tools/standalone_split.py` and its
  generated manifest `beers/tools/split-manifest.tsv` say which files form
  the vendored HiGHS block and which Beers owns; `third_party/highs/VENDORED.md`
  and `third_party/highs/patches/` record every vendored patch against HiGHS
  v1.15.1; the test `beers_vendored_split` and a CI step check the records
  against the pristine v1.15.1 tree and that no vendored file includes a
  `beers/` header outside the listed exceptions (#310).
- The exact strong-duality rows (`bilevel_sd_exact_row`) have one builder
  for every source of its two conditions: the linking leader variables are
  binary (declared under `-r mip-lp`, or implied by the structure in either
  relaxation), and the linked follower duals are bounded (by the bilevel
  presolve, or by the reachability bound of a gated network). Under
  `-r mip-lp` this covers instances whose linking leader variables are all
  declared binary, without a structural certificate. The rows replace only
  the root strong-duality block: the complementarity pairs stay in every
  case, so presolve, propagation, probing, restarts and the pair heuristics
  work as on any pair model, the tree branches on the leader first, and the
  generic MIP cuts and primal heuristics run as well (not the generic cuts
  inside sub-MIPs).
- A user solution whose length is not the column count of the model is
  declined with a message instead of being read.
- The solving report states the solve's own work (`Work`: the LP work of the
  whole solve with every heuristic's work excluded, at the end of the root
  and of the solve, in effort seconds) and, under `-V`, a Heuristics table
  per engine with calls, effort charged, wall time, points, injections and
  stop reasons; no search decision reads either (#461).

### Changed

- `KktHeuristics` is the thin dispatcher of the heuristic drivers: it
  decides what runs at which call point and builds the drivers, and
  `RootHeuristicPass` has its own header and calls the drivers; trees and
  output identical.
- The host of the user-defined heuristics is a class of its own,
  `UserHeuristicHost`; trees and output identical.
- PADM in the KKT heuristics (instance build, root runs and lanes, node
  PADM) is a driver class of its own, `PadmDriver`, which reads the
  completion's point through `GreedySeed`; trees and output identical.
- The dual-vertex search of the KKT heuristics, with its root-LP lane and
  no-point fallback, is a driver class of its own, `DvsDriver`; trees and
  output identical.
- The greedy completion of the KKT heuristics, with the polish of its
  points and the per-separation-round lane, is a driver class of its own,
  `GreedyDriver`; trees and output identical.
- The KKT heuristics' shared units are classes of their own:
  `HeuristicFacts` (effective bounds, leader twins, root dual bound, the
  point-in-hand test), `CandidateInjector` (try, inject, KKT point
  assembly) and `HeuristicReport` (table, attribution, heuristics report);
  trees and output identical.
- A pull request opened against `main`, the stable branch, is moved to
  `develop` by the `retarget-pr` workflow, except a `release/*` or
  `hotfix/*` branch and the owner's own; `CONTRIBUTING.md`, `RELEASING.md`
  and `AGENTS.md` describe `main` as the default branch.
- No machine name or home-directory path in the tree: the docs say machine A
  and machine B for the two measurement machines, `sd_capacity_bound.md`
  names its run in the evaluation records, and the provenance string of 11 LP dumps in
  `beers/check/lp_dumps/` keeps `benchmarks/...` without the home directory.
- The instance tests compare their answer with the instance's optimum for
  their relaxation: `beers/check/reference_optima.txt` has a relaxation
  column, holds the mip-lp optima the registrations wrote as literals and
  the optima of the most-used test instances, and `check_kkt_bounds.py`
  fails an Optimal, Infeasible or Unbounded answer it cannot judge; its
  unused `--solver-backend` is gone.
- The banner and `beers --version` read "Beers <version>", without the
  HiGHS version; the README and the website credit HiGHS.
- Website: the Tap list lists the exit codes in numeric order and opens
  with "Pour your own", three commands that set switches with `-o`, an
  options file and a preset.
- The public pair branching header `beers/mip/ComplementarityBranching.h`
  reaches 4 headers instead of 100: the pair value struct has its own header,
  `beers/mip/ComplementarityPairValue.h`, and the branching header no longer
  includes the MIP solver data header; trees identical (#514).
- The engine's bound and cost edits from an edit log are built by one
  function, `editsFromLog` (`beers/lp_iface/BeersLpEditLog.{h,cpp}`), for
  the engine implementation's own engine, the node route and the cleanup
  lane; trees identical (#510).
- The simplex solve interface `BeersSimplexSolver` carries only what every
  implementation answers; the engine's retained states, own basis form,
  services answered from a retained state and own paths for hinted requests
  form the separate interface `BeersSimplexRetainedState`, reached through
  `BeersSimplexSolver::retained()` (null for the built-in), and each call
  site in the object states its answer without one. The own basis form is
  the neutral `LpBasis` passed by reference (`Highs::getSimplexOwnBasis`,
  `setSimplexOwnBasis` lose the form id and the untyped pointer), and `bind`
  hands the LP read only; trees identical (#503).
- The state types of the MIP data own their behaviour: the complementarity cut
  regimes are a `CutPhase` enum with their transitions on `CutGlobalizeState`,
  the memory-stop latches are methods of `MipLimits`, the deferred node-query
  queue operations are methods of `UserSolutionState`, and `init()` no longer
  assigns the Beers counters the values they start with. Behaviour unchanged.
- The complementarity pair check is written once in
  `beers/mip/ComplementarityPairCheck.h`: the pair residual, the plain measure,
  the named verdicts of the presolved gate, the incumbent gate, the rejected-leaf
  branching and the separation trigger, and one walk over the original-space
  pairs shared by the final check and the rejected-leaf scan; the strong-duality
  link coverage rule is one function used by the root gate and the stored-box
  policy. Behaviour unchanged.
- `beers_floor_during_submip` becomes `beers_submip_call_starting_stopped`:
  the test helper trips the free-memory floor at a guessed-cutoff call's start
  and holds the call until a worker has latched it, so the test checks without
  a clock race that a call starting with the tree's stop set ends at once
  (#473); `beers_floor_during_submip_root`, the floor tripping while the call
  works, keeps its wall-clock bound and its `beers_timing` label. The other
  tests with a wall-clock bound among their checks carry `beers_timing`, and
  the interrupt-latency case of the unit tests raises the flag at a fixed
  simplex interrupt point of the solve and requires Interrupted.
- `BEERS_NODE_HEUR_START` is read once per solve with the other heuristic
  options, so the warning for a non-numeric value prints once, during
  preparation, also in a solve where no node heuristic runs; the
  complementarity probe pass loses a value it computed and never read and
  an unused parameter.
- The asynchronous tree search of pair models at two or more threads is the
  class `beers::mip::AsyncTreeSearch` (`beers/mip/AsyncTreeSearch.{h,cpp}`),
  out of `TreeSearchDriver::run`: its shared state is data of the class, with
  a statement of which thread uses each member, its lambdas are member
  functions, and the driver keeps the serial loop and the incumbent restart
  check; serial trees identical, parallel runs reach the same results (#489).
- The public headers include what their declarations need: `beers/core/solver.h`
  includes only `options.hpp`, `status_codes.hpp` and
  `beers/padm/relaxation_mode.h` (the `RelaxationMode` enum, now in a header of
  its own, included by `padm_reformulation.h`) and forward-declares
  `KktReformulation` and `BilevelHeuristic`; it no longer pulls in
  `kkt_reformulation.h`, `bilevel_heuristic.h`, `env_flag.hpp`, `pbc.hpp`,
  `mip_solver_exit_codes.hpp` or `<unistd.h>` (a translation unit that includes
  only `solver.h` reads 4 project headers instead of 100, 1.0 MB preprocessed
  instead of 4.3 MB). Code that includes `solver.h` and constructs or uses a
  `KktReformulation` must include `beers/core/kkt_reformulation.h`, and code
  that derives from or names the members of `BilevelHeuristic` and its context
  and sink types must include `beers/core/bilevel_heuristic.h`, as the example
  does. `kkt_reformulation.h`, `instance_data.h` and `options.hpp` drop the
  headers and standard headers their declarations do not use. The install step
  installs the HiGHS-side headers as before and only a named list of Beers
  headers (`beers_public_headers`, `beers_support_headers` in
  `cmake/sources.cmake`): 63 instead of 119, `beers/padm/relaxation_mode.h` and
  `beers/util/log_layout.hpp` (the live display of a host program) among the
  public ones; these internal headers are no longer installed:
  core/bilevel_rounding.h, core/dual_vertex_search.h, core/heuristic_budget.h,
  core/heuristic_engine_state.h, core/heuristic_latches.h,
  core/heuristic_manager.h, core/heuristic_options.h, core/heuristic_results.h,
  core/kkt_heuristics.h, core/solver_heuristics.h, core/strategy_cuts.h,
  data/aux_file_parser.h, data/aux_lp.h, data/instance_loader.h,
  lp/BasisFactor.h, lp/BasisFactorImpl.h, lp/Bits.h, lp/Config.h, lp/Decline.h,
  lp/DualSimplex.h, lp/DualState.h, lp/Engine.h, lp/Env.h, lp/EtaFile.h,
  lp/ExactSign.h, lp/IndexedVector.h, lp/LpData.h, lp/MinorFactor.h,
  lp/MinorUpdate.h, lp/RatioTest.h, lp/SolvePathModel.h, lp/Timers.h,
  lp/Tolerances.h, lp_iface/BeersLpCleanupLane.h, lp_iface/BeersLpEditLog.h,
  lp_iface/BeersLpNodeState.h, lp_iface/BeersLpRoute.h,
  lp_iface/BeersLpRoutes.h, lp_iface/BeersLpStartStore.h,
  lp_iface/BeersSimplex.h, lp_iface/LpEnginePresets.h, lp_iface/LpRequestDump.h,
  mip/ComplProbeSettings.h, mip/ComplementarityCuts.h, mip/LambdaCleanupTrace.h,
  mip/ProbePass.h, mip/SdRootAggregate.h, mip/TreeSearchDriver.h,
  mip/root_primal.hpp, node/cut_handover.h, padm/default_terminator.hpp,
  padm/options.hpp, padm/padm_heuristic.h, padm/status_codes.hpp,
  padm/time_traits.hpp, util/CondVarWait.h, util/MemoryProbe.h,
  util/det_effort.hpp (#490).
- The live terminal footer, its redraw thread, its exit handler and its
  handlers for SIGINT, SIGTERM, SIGHUP and SIGQUIT belong to the `beers`
  executable (`beers/app/TerminalFooter.cpp`); the library keeps the progress
  state and exposes it to a host program through `util::LiveDisplay` and
  `util::live_frame` (part of #463). For library users: a program that calls
  `Solver::solve` with stdout on a terminal no longer gets the footer, the
  redraw thread or the signal handlers, and with `BEERS_BNB_PLOT=1` it no
  longer gets the chart under the tree view's final table; the table stays,
  as in a piped log, not cut to the terminal width. The command-line program
  is unchanged.
- The complementarity separator's statistics (`BEERS_CUT_DIAG`,
  `BEERS_CANDSTAT`, `BEERS_FLOORSTAT`, `BEERS_COMPL_GLOBAL_STATS` and the
  `[depthstat-cut]` lines of `BEERS_DEPTHSTAT`) belong to the MIP solve, its
  sub-MIPs included, and print at the end of each top-level solve of a model
  with pairs instead of once at process exit: two such solves in one process
  print one block each, not one accumulated block; nothing is printed for a
  pair model that the bilevel driver closes without entering the MIP solver,
  for a solve that leaves by an exception, or by a process that solves no
  pair model; and the `[depthstat-round]`/`[depthstat-loop]` lines, still
  printed at exit, now follow them.  The five switches and
  `BEERS_NODE_PROFILE` are each read once, at their first use, and fixed for
  the process (`BEERS_NODE_PROFILE` through `beers_node_profile()`) (#485).
- The complementarity probe pass is the class `beers::mip::ProbePass`
  (`beers/mip/ProbePass.{h,cpp}`): the state its lambdas shared is data
  members, the lambdas are member functions, and `run()` is the sequence of
  the pass's phases; `ProbeProof`, `ProbeShare`, `ProbePassConfig` and
  `ProbePassOutputs` live in its header; trees and probe outcomes identical
  (#484).
- The heuristics read the KKT reformulation through a const view
  (`KktView`) instead of a friend declaration, and their state, hook and
  setup live on `SolverHeuristics`, which the `Solver` owns; node PADM and the
  user node heuristics share one node cadence type (part of #463). For library
  users: `KktReformulation` no longer has `add_user_heuristic`,
  `num_user_heuristics`, `user_heuristic_names`, `setup_root_heuristics`,
  `set_heuristic_time_budget`, `install_greedy`, `greedy_dom_shift` (now on
  `KktView`) or the `PadmRootOptions`/`HeurResult` aliases (now on
  `SolverHeuristics`); user heuristics are registered through
  `Solver::add_heuristic` as before. `KktReformulation::run_mip()` called
  directly prints no heuristics summary (the solver passes it as the
  `after_solve` callback). The heuristic state (registered user heuristics,
  latches, results, engines, budgets) belongs to one `Solver`: a second
  `Solver` on the same reformulation starts clean instead of inheriting the
  first one's registrations, and destroying the `Solver` takes the heuristic
  hook off the KKT model.
- The Beers memory limits, reported tallies and log display state of
  `HighsMipSolverData` are held in three Beers structs, `MipLimits`,
  `MipCounters` and `MipDisplay` under `beers/mip` (#478).
- The heuristic state on `HeuristicManager` is held in parts: the budget
  (`HeuristicBudget`), the one-shot latches (`HeuristicLatches`), the root
  heuristics table (`HeuristicResults`) and one state struct per engine
  (PADM, greedy, rounding, DVS, user heuristics); the heuristic options (the
  PADM options, the feature controls, the KKT model's feasibility tolerance,
  gap tolerances and value limit) are resolved once at the heuristic setup
  into `HeuristicOptions` instead of being read from the model at each call
  (#487).
- The C++ test programs under `beers/check` share their support code (check
  styles, tolerance compares, check-LP reading, scheduler attach, output
  capture) through `TestUtil.hpp`, `LpRouteTestSupport.hpp` and
  `SolveTestSupport.hpp`, and the Python checkers share theirs (reference
  optima, report parsing, arguments) through `beers_check_lib.py` (#483).
- The Beers test registration is split into one file per subject under
  `beers/check/registration/`, every test registered through helpers that
  take its command and properties in one call; tests carry the labels
  `beers_unit`, `beers_instance`, `beers_timing` or `upstream`. The test list
  is unchanged (#480).
- The state of the complementarity pair probe that `HighsMipSolverData` keeps
  across probe passes (pass gate, budget trackers, report tallies, probe LP,
  improving-solution bound, pseudocost harvest, leverage pairs) is one
  `beers::mip::ComplProbeState` member in `beers/mip/ComplProbeState.h`;
  trees identical (#477).
- The state of the restart policy of pair models that `HighsMipSolverData`
  keeps across tree searches (stall flag, incumbent-restart count,
  guessed-cutoff restart request, incumbent cutoff check results) is one
  `beers::mip::PairRestartState` member in `beers/mip/PairRestartState.h`,
  which also holds the test whether the incumbent cutoff check applies;
  trees identical (#482).
- The remaining Beers state of `HighsMipSolverData` outside the asynchronous
  tree is held in four Beers structs under `beers/mip`: `RootPrimalState`
  (guessed-cutoff sub-MIP, candidate one-opt, complementarity LNS effort),
  `UserSolutionState` (node cadence, deferred node queries, effective boxes,
  user-solution certification), `SdRootState` (strong-duality root rows and
  the first LP's seed) and `CutGlobalizeState` (node-cut globalization and
  cut-usefulness regime); the unread `clns_time_` is removed; trees
  identical (#488).
- No environment variable carries data between layers of the solver: the
  node cadence of the heuristic hook is a setting of the solver object,
  `Highs::setMipNodeQueryFrequency`, instead of `BEERS_USERSOL_NODE_FREQ`
  (#470, #472), and the verbosity is set once per solve from
  `Options::verbose` (or `BEERS_VERBOSE` for a library caller) and read through
  `beers_verbose()`, so two solves of one process each keep their own (#470).
- The Beers LP dual simplex unit `beers/lp/DualSimplex.cpp` is split into files of the same class
  by concern (model, basis, shifts, verification, recovery, checkpoints, bound, certificates,
  exports, `PrimalPhase2.cpp`); the dual loop and its inlined steps stay in `DualSimplex.cpp`,
  function bodies are unchanged and trees identical (#464).
- The Beers LP engine holds the incremental verification base of `DualSimplex` in an owned struct
  `VerifyState` with its own sizing for a load and a row event (#495).
- The Beers LP engine holds the Lagrangian bound and cutoff-check state of `DualSimplex` in an
  owned struct `BoundState` with its own sizing for a load and a row event (#496).
- The Beers LP engine holds the primal simplex state of `DualSimplex` (candidates, rejections,
  ratio-test scratch, Devex weights, bound perturbation) in an owned struct `PrimalState` (#497).
- The Beers LP engine holds the entry perturbation's bounds and cache of `DualSimplex` in an owned
  struct `PerturbCache` (#498).
- The Beers LP engine holds the Farkas check results and the tolerance-mix scratch of
  `DualSimplex` in an owned struct `FarkasScratch` (#499).
- The test fault hooks and test-only reads of the Beers LP `DualSimplex` are reached through
  `testHooks()`; the engine's public surface carries no test-only members (#500).
- The Beers LP engine's settings that no caller changes are constants in `beers/lp/Config.h`, the
  modes no caller selects are gone, the recovery's standalone attempts restore the settings by a
  scope guard, `beers/lp_iface/LpEnginePresets.h` names the engine configurations of the adapter, and
  the weight-update rule, the iteration cap and the Devex restamp are written once; trees identical (#471).
- The conversions between the solver object's LP types and the engine's neutral model, basis,
  basis-status and sense types are written once in `beers/lp_iface/BeersHighsConversions.{h,cpp}`,
  with compile-time checks of the basis-status value correspondence; `BeersObjectLp`,
  `BeersSimplex`, the request dump and the replay tool (all but its model conversion from the
  object's LP) use them; the simplex interface
  `BeersSimplexSolver` is a solve interface over the retained-state interface
  `BeersSimplexRetainedState`; trees identical (#479).
- The heuristic driver `beers/core/kkt_heuristics.cpp` is split into one source
  file per concern (dispatch, bounds, root pass, DVS, node schedule, candidates,
  PADM, greedy, report, user heuristics) with unchanged function bodies; the
  unused `HGSOptions`, `SolutionHandler` and the empty `public:` block of
  `KktReformulation` are deleted; trees are unchanged (#466).
- Eight leaf headers sit in the directory of their users: `env_flag.hpp`,
  `log_layout.hpp`, `det_effort.hpp` and `feature_controls.h` in `beers/util`,
  `root_primal.hpp` in `beers/mip`, `time_traits.hpp` in `beers/padm`,
  `AuxiliarySolve.h` in `beers/lp_iface`, and the engine's model, basis and
  sparse-vector types in `beers/lp/LpTypes.h`, which `LpSolverTypes.h`
  includes; `beers/core`, `beers/padm`, `beers/lp` and `beers/app` leave the
  directory include cycle and `beers/lp` includes nothing outside itself (#465).
- The members of `HighsMipSolverData` written for Beers are in files named
  after their concern: `MipSolverDataPairs.cpp`, `MipSolverDataRestart.cpp`,
  `MipSolverDataRoot.cpp`, `MipSolverDataMemory.cpp`, `MipSolverDataExternal.cpp`,
  `MipSolverDataCertify.cpp` and `MipSolverDataTreeSnapshot.cpp` next to
  `MipSolverDataProbe.cpp` and `MipSolverDataRemap.cpp`; two write-only
  CLNS ladder fields are gone, and the node-cut and separation-round depth
  statistics share one depth-bucket helper (#467).
- PADM declares a partial minimum without the confirming alternation once the 1st block's
  next costs equal its last ones, one rule for LP and MIP blocks: under `-r mip-lp` 4 to 14 of a root
  run's 11 to 30 MIP block solves were such confirmations (89-instance panel: same 59 solved,
  wall time 0.941, bmilplib 0.770; `-r lp-lp` trees unchanged) (#448, #460, #462).
- Website: the home page and How it's brewed say that Beers is a hard fork of
  HiGHS 1.15.1, what it keeps of HiGHS and what Beers added, with the request
  to cite HiGHS; `AUTHORS` and `beers/README.md` point to HiGHS as well.
- `LICENSE.txt` states that Beers contains code derived from HiGHS and points
  to the HiGHS licence notice in `third_party/highs/LICENSE.txt`.
- On the upstream ports branch, names Beers wrote lose the HiGHS prefix: the cut
  helpers (`CutSafety.h`, `CutSense.h`, `CutSense`, `BoxInterval`,
  `roundCutRhs` and the other rounding and dropping functions), the heuristic
  hook (`MipHeuristicHook`, `MipHeuristicCallPoint`), the condition-variable
  wait (`beers/util/CondVarWait.h`), `BEERS_FORCE_INLINE` and the temporary
  MPS file `beers_mps_XXXXXX`; names from HiGHS code keep their names. The
  install tree has no `highs_export.h`, which nothing used (#415).
- Website: How it's brewed and the tap notes describe the exact
  strong-duality rows next to the pairs, and the restarts and sub-MIP that
  they bring to `-r lp-lp` models; `beers_lp.md`, `AGENTS.md` and the
  development skill match the solver as well, and `solver_flow.md` and
  `solver_options.md` say that the dual vertex search, the stock primal
  heuristics and the generic separators run on exact-row models (#455).
- Under the internal `-r mip-lp` the bilevel primal heuristics (completion,
  rounding, dual vertex search, root and node PADM, user heuristics) run
  also when the leader has integer columns, each keeping those columns
  integral; the dual vertex search walks at fixed integer columns instead of
  refusing every model with one (so it also runs on exact strong-duality
  models under `-r lp-lp`), and a MIP first block of PADM is bounded and
  booked by a deterministic work measure and runs without sub-MIPs,
  probing and solution enumeration (#104).
- On the network-interdiction instances with an implied-binary leader
  (`tree-*`, `rndgraph-*`) the exact strong-duality formulation keeps the
  complementarity pairs, where it dropped them before. At `-j 2` and above
  these models now run the asynchronous tree.
- `bilevel_derived_dual_bounds=off` switches the closed-form dual bounds off
  for every model; it was overridden where the structural certificate of
  the exact strong-duality rows held.
- On the upstream ports branch, CI runs for ready pull requests into
  `feat/upstream-1.16-ports`, and CI and the test `beers_split_names` check
  that the rename map is applied (`standalone_split.py names --check`) (#437).
- On the upstream ports branch, the README, the website, `CITATION.cff`,
  `third_party/highs/VENDORED.md` and the CMake build notes present Beers as a
  bilevel solver derived from HiGHS: what HiGHS provides, what Beers adds, and
  that Beers is not a general LP or MIP solver (#431).
- On the upstream ports branch, the second root-heuristic seed is the
  optimum of the plain LP (the presolved model without the strong-duality
  rows) instead of the first root LP's, so greedy and PADM run from a point
  that does not depend on which optimal vertex the root LP returns; one
  extra LP where an aggregated row is appended (#424).
- On the upstream ports branch, the automatic choice of the face-canonical
  branching point is independent of which optimal vertex the node LP
  returns: it requires a finite bound on every pair dual and counts the
  violated pairs at the canonical point only, instead of comparing that
  count with the vertex's (#413).
- On the upstream ports branch, `third_party/highs/VENDORED.md` is the one
  document on the fork's relation to upstream HiGHS: base, which changes are
  bilevel-specific, and every patched upstream file (#422).
- On the upstream ports branch, the member functions written for Beers of
  the forked node queue, search, separation and debug solution move
  to `beers/mip/*Members.cpp`, so the forked files hold the upstream
  members; every solve is unchanged (#406).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsMipSolverData` move to `beers/mip/MipSolverDataProbe.cpp`,
  `MipSolverDataRemap.cpp` and `MipSolverDataMembers.cpp`, and the pair value
  and branching-point types of its header become `beers::mip` types; every
  solve is unchanged (#407).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsMipSolver` and `HighsDomain` move to
  `beers/mip/MipSolverMembers.cpp` and `beers/mip/DomainMembers.cpp`; every
  solve is unchanged (#408).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsLpRelaxation` move to `beers/mip/LpRelaxationMembers.cpp`,
  `LpRelaxationFace.cpp` and `LpRelaxationRootRace.cpp`; every solve is
  unchanged (#409).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HPresolve` and `HighsPostsolveStack` move to
  `beers/presolve/ComplementarityPresolve.cpp` and `PostsolveAffineMap.cpp`,
  with the presolve timing they share in `beers/presolve/PresolveTiming.h`;
  every solve is unchanged (#410).
- On the upstream ports branch, the member functions written for Beers of
  the forked solver object `Highs` move to
  `beers/lp_data/SolverSimplexMembers.cpp` and `SolverBilevelMembers.cpp`,
  with the annotation remap of a deletion from the forked
  `HighsInterface.cpp`; every solve is unchanged (#411).
- On the upstream ports branch, the Beers declarations outside the classes
  of the forked MIP and presolve headers move to Beers headers that those
  headers include, and `HighsMipWorker::resetSearch`, the separation
  destructor and the domain's two-sided row scan, anchored long-row scans
  and upper-bound infeasibility test move to Beers files; every solve is
  unchanged (#454).
- On the upstream ports branch, the free Beers helpers of the forked
  separation, MIP solver and MIP solver data (the generic-separator gate,
  the depth statistics, the status names, the root-timing block, the repair
  LP set-up) and `HighsMipSolverData::publishTreeSnapshot` move to Beers
  files, with their declarations in `beers/mip/SeparationHelpers.h`,
  `MipSolverHelpers.h` and `RepairLp.h`; every solve is unchanged (#451).
- On the upstream ports branch, presolve finds the complementarity pairs of
  an empty member column through a column index instead of scanning every
  pair, with identical reductions: presolve of `neos-873061_0_100` takes
  1.7 s instead of 4.6 s (#326).
- On the upstream ports branch, the MIP presolve gives a continuous column
  with an infinite bound an infinite capacity-threshold range, as the tree
  does: presolve derives the bounds the tree's propagation derives (on
  interdiction models the pair primals' upper bounds) and they are model
  bounds for every later step, the strong-duality root block included.
  Against develop on 10 seeds, mip-lp: generalized interdiction 1.087 and
  148 solved against 154 (general30-20-10-20-20-7 4.35x through its
  first-tree incumbent; without it 0.997; general20-30-20-20-20-8 and
  general30-30-30-20-20-5 solve 1 of 10 each, against 7 and 2, and
  reach develop's tree size when the optimum is known from the start),
  knapsack interdiction 0.948 and 196 solved against 195 (#274).
- On the upstream ports branch, the LP relaxation of a pair model keeps the
  model's free sides of pair duals and of continuous columns outside every
  pair until the first restart (from then on it uses the domain's bounds),
  PADM runs again from the leader-lifted root
  point when its run from the root point misses the root bound, the DVS run
  from the lifted root point comes before the DVS run without a point, and
  an unbounded root LP is checked against the domain's bounds. Against
  develop (10 seeds): lp-lp knapsack interdiction 0.913, satellites 1.033,
  clique interdiction 1.001; mip-lp knapsack interdiction 1.001 (interKP
  0.996), clique interdiction 0.924, generalized interdiction 1.034 (#247).
- Solves that never had complementarity pairs (plain MIPs, bilevel models
  whose pairs the bilevel presolve removes) and their sub-MIPs plunge
  depth-first, as upstream HiGHS 1.16 does: about 9 % less branch-and-bound
  time on the inter-fire family at one thread; solves that start with pairs
  keep their search (#206).
- A solve whose restart leaves a model without complementarity pairs plunges
  depth-first from that restart on, with its sub-MIPs: branch-and-bound time
  0.968 on the 309 affected collection instances (mip-lp, knapsack
  interdiction 0.943); other solves keep identical trees (#235).
- The strong-branching iteration budget is a quarter of the former one until
  the third restart, as in upstream HiGHS 1.16 (#3213): inter-fire
  branch-and-bound time 0.895 at one thread; pair-model trees unchanged
  except a few mip-lp cells (#215).
- The built-in simplex (literature preset, `bilevel_simplex_solver=highs`)
  clears dual phase 2's free-variable list when phase 1 starts, and HFactor
  keeps a column's minimum pivot at the absolute pivot tolerance (upstream
  HiGHS #3353, #3352, #3354); two solve errors of upstream's regression
  models are gone, `beers-lp` trees are unchanged (#220).
- On the upstream ports branch, upstream HiGHS lives in `third_party/highs/`
  in upstream's own layout: the verbatim and patched sources, upstream's unit
  tests and instances, `extern/`, the C++ example, and upstream's README,
  `AUTHORS`, `LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`. The
  move is generated by `beers/tools/standalone_split.py` and changes no
  source file (#312).
- On the upstream ports branch, the upstream files Beers changed most (the
  `Highs` object with its options and model type, the MIP solver and its data,
  search, domain, LP relaxation, node queue, separation and debug solution,
  presolve and the postsolve stack) and the simplex interface live in
  `beers/forked/` with their HiGHS names; the library is defined in
  `beers/CMakeLists.txt` and the `beers` executable in
  `beers/app/CMakeLists.txt`; `HighsCutSense.h` and `HighsCutSafety.{h,cpp}`,
  written for Beers and included by vendored files, live in the vendored
  block. Generated by `beers/tools/standalone_split.py`; the only source
  edits are the include lines that name those three files (#313).
- On the upstream ports branch, the Beers Catch test cases run in their own
  binary `beers-unit-tests` under `beers/check/`, alone and in any order;
  the upstream test files they lived in are verbatim upstream (#212).
- On the upstream ports branch, the Beers files and types lose the HiGHS-style
  prefix (`beers/mip/ComplementarityBranching.h`, `beers/util/MemoryProbe.h`,
  `beers/data/model_ops.h`, `LambdaCleanup`, `HighsLp::SdTemplate`, ...),
  the Beers MIP features live in `namespace beers::mip`,
  the 116 ctest names ending in `_highs_bnb` drop that suffix, each forked file names its
  upstream file, and the record of upstream ports is
  `third_party/highs/PORTS.md`; `standalone_split.py names` applies
  `beers/tools/rename-map.tsv` to a branch with the old names (#369).
- On the upstream ports branch, the memory probe lives in
  `beers::memory_probe`, the LP relaxation's deferred incumbent writes are
  `DeferredSolution`, the ctest names `beers_rounding_budget_<case>`,
  `beers_user_service_budget` and `beers_deterministic_backend` carry no
  `highs` infix, and `beers/tools/rename-to-beers.py` with its keep markers
  is gone (#377).
- On the upstream ports branch, the seven options Beers added to the MIP
  layer carry the prefix `bilevel_` instead of `mip_`
  (`bilevel_complementarity_branching_policy`,
  `bilevel_complementarity_branching_point`,
  `bilevel_complementarity_cut_limit`, `bilevel_complementarity_cut_frequency`,
  `bilevel_best_bound_node_interval`, `bilevel_max_tree_memory`,
  `bilevel_min_free_memory`); the literature preset sets
  `bilevel_complementarity_branching_point=node`, and an option under the
  `mip_` spelling is a usage error that names the `bilevel_` option (#377).
- On the upstream ports branch, the library is `libbeers` (`libbeers.so`,
  CMake target `beers::beers`, package `beers` with `beers-config.cmake`,
  pkg-config `beers.pc`), versioned from `beers/VERSION` (0.5.2, SOVERSION
  0.5); the install include directory stays `include/highs`, and configure
  removes `libhighs*` files from the library output directory (#377).
- On the upstream ports branch, the help, option errors, the banner row of
  `--no-builtin-root-heur` and the model-status errors name Beers' parts
  instead of HiGHS (`Error: option: unknown option name or invalid value in
  'k=v'.`), the unused solution source `Y` (HiGHS solution) is gone, and the
  flag `--highs-option` is a usage error that names `-o`, which does the
  same (#377).
- On the upstream ports branch, the CMake project is `BEERS` with the
  version of `beers/VERSION`: the documentation installs to
  `share/doc/BEERS`, the CPack vendor is the Beers authors, the exported
  compatibility property is `INTERFACE_BEERS_MAJOR_VERSION`, and
  `beers-config.cmake` sets `BEERS_VERSION` to the Beers version; the
  `HIGHS_*` variables the vendored block reads are set from
  `third_party/highs/Version.txt` (#377).
- On the upstream ports branch, the cut helpers `HighsCutSafety.{h,cpp}` and
  `HighsCutSense.h`, written for Beers, live in `beers/forked/mip/` beside the
  forked MIP files; the vendored files that use them include them as forked
  headers (#327).
- `measured_negatives.md` records three measured dead ends for the instances
  whose strong-duality block is refused for a free link dual: bounds from the
  relaxation, a level-1 RLT lift of the dual system, and a sign split of the
  free duals.
- The test suite holds under machine load: the two load tests run alone and
  load only the CPUs the process may use, multi-thread solver tests declare
  their threads to ctest, clock-bound instance tests end on node limits with
  the time limit as a hang guard, and tests judged by an output pattern also
  check the exit code (#468).
- `BeersLpCleanupReplay.cpp` and `ab_compare.py` live in `beers/tools/` (#469).
- The root reduced-cost snapshot of the complementarity probe is one
  struct, `beers::mip::ComplRootSnapshot`, held as `compl_root_` (#512).
- The incumbent restart check of the tree search of pair models is the
  class `beers::mip::PairRestartCheck` (`beers/mip/PairRestartCheck.{h,cpp}`),
  owned by `TreeSearchDriver` and passed to `AsyncTreeSearch` by reference;
  the predicate of the mixed-model restarts is `mixedPairRestartsApply`
  (#502).
- The gate of the incumbent-triggered restart and the thresholds of the
  incumbent cutoff check of pair models are pure functions over their
  inputs (`beers::mip::incumbentTriggerDue`, `cutoffCheckIntegersDecide`,
  `cutoffCheckPairsDecide`, `cutoffCheckVerdict`), covered branch by branch
  by the unit test `beers_unit_pair_restart_decisions` (#507).

### Removed

- The `move` command of `beers/tools/standalone_split.py`, with its edit
  tables and path rewrite: the split it carried out is in the tree; the
  `manifest`, `records`, `names` and `check` commands are unchanged.
- The probe value gate judges re-solves in groups only; the mode that judged
  every re-solve on its own, which no run selected, is gone, and so is the
  test accessor `liveLp()` of the Beers LP engine, a duplicate of `data()`.
- On the upstream ports branch, upstream parts without a bilevel use: the
  documentation site, the examples no build compiles, the NuGet, Julia,
  COIN-OR, Nix, web-demo and vcpkg packaging, the GPU build of PDLP, code
  upstream never calls (`highs/test_kkt`, `HPresolve::debug`, the
  refactorization and INVERT-extension paths of `HFactor`), the Python
  bindings and the C, C# and Fortran interfaces; trees are unchanged (#291).
- On the upstream ports branch, PDLP (cuPDLP-C and HiPDLP, the `pdlp` and
  `hipdlp` values of `solver`, the `pdlp_*` options) and the first-order
  method of the LP interface; trees are unchanged (#292).
- On the upstream ports branch, HiPO with its AMD, METIS, RCM and BLAS
  libraries and the extras library, the `HIPO` build option, the `hipo`
  solver values and `hipo_*` options, and the HiPO lane of the root LP
  race (IPX is the one lane); trees are unchanged (#293).
- On the upstream ports branch, the `highs` executable with CLI11, its
  ctest instance cases and the plain-MIP checks of the Beers suite that ran
  it (`beers_plain_mip_identity`, the plain-MIP arm of
  `beers_lambda_probe_propagation_identity`); trees are unchanged (#294).
- On the upstream ports branch, the QP solver (`qpasm`, the `qp_*`
  options); an instance with a quadratic objective is refused with one
  message by the instance loader and PADM; trees are unchanged (#295).
- On the upstream ports branch, the Beers code that the refusal of quadratic
  instances leaves unreachable: the quadratic blocks of the instance data
  and their loader, model-builder, PADM and solution-handler terms, the
  Hessian helpers, the quadratic-follower stand-downs of the lower-level
  presolve and the follower unboundedness check, and the QP checks of the
  engine's ranging and reduction; trees are unchanged (#297).
- On the upstream ports branch, the check for quadratic constraints of the
  models Beers builds (`hgs_is_qcp`, `constraints_all_linear`), which always
  passed; trees are unchanged (#304).
- On the upstream ports branch, `Highs` API features Beers never calls: the
  IIS and the feasibility relaxation, iCrash, multi-objective solves, the
  standard form LP, the deprecated methods with the hot start record and
  the INVERT pivot recording behind it, and uncalled accessors, with the
  options of the removed features (`iis_strategy`, `iis_time_limit`,
  `write_iis_model_file`, the `icrash*` options, `blend_multi_objectives`)
  and the options no code reads (`simplex_crash_strategy`, `mip_ipm_solver`,
  `write_model_to_file`, `write_presolved_model_to_file`,
  `write_solution_to_file`, `write_presolved_model_file`); trees are
  unchanged (#305).
- On the upstream ports branch, diagnostics no Beers path or test switches
  on: the unused `MipTimer` class, and the built-in simplex's
  transformation-stage density regression, summary-data analysis and
  INVERT form analysis, and the model-data analysis of `highs_analysis_level`,
  with the statistics only their reports read; the debug-level checks stay;
  trees are unchanged (#306).
- On the upstream ports branch, solver functions without a caller in the
  tree (forked and vendored MIP, presolve, postsolve, simplex, factor, model
  and utility helpers, `HighsDynamicLibrary`, `HighsRaceTimer`); trees are
  unchanged (#350).
- On the upstream ports branch, the PBM image writer of the constraint matrix
  and the Hessian (`Highs::matrixImage`, the options `write_matrix_image` and
  `write_hessian_image`); trees are unchanged (#352).
- On the upstream ports branch, debug code behind `const bool` switches fixed
  to false outside the built-in simplex and factorization (reports, dumps and
  asserts of `Highs`, the MIP solver, presolve, postsolve and the MPS reader,
  with `removeRowsOfCountOne`); trees are unchanged (#353).
- On the upstream ports branch, the built-in simplex's debug reports and its
  simplex and factor timers (`SimplexTimer`, `FactorTimer`, the clock calls
  and the factor-timer arguments of `HFactor` and `HSimplexNla`); trees are
  unchanged (#356).
- On the upstream ports branch, the analysis-level bits nothing reads (8 solver
  time, 32 NLA time, 64 MIP data, 256 presolve time); `highs_analysis_level`
  accepts 0 to 150; trees are unchanged (#357).
- On the upstream ports branch, cost and bound ranging (`Highs::getRanging`,
  the option `ranging`, the ranging method of the simplex interface) and the
  ill-conditioning analysis (`Highs::getIllConditioning`), with the tests of
  only these; trees are unchanged (#359).
- On the upstream ports branch, functions of Beers' own code that nothing
  calls (data helpers, LP-interface accessors and conversions, the PADM
  solver-name getters); trees are unchanged (#360).
- On the upstream ports branch, the built-in simplex's iterative refinement
  of the proof row and its dual-feasibility debug check (switches fixed to
  false), the Beers LP statistics nothing reads (the factor's
  Forrest-Tomlin, compact and eta-pass statistics, engine counters without a
  reader, `Engine::lastStatus`) and `PadmHeuristic::copyright`; trees are
  unchanged (#368).
- On the upstream ports branch, interface code Beers never calls: the IPX C
  interface, the IPX helpers without a caller (starting-point loader,
  debugging getters, the BasicLU object solves), `Highs::crossover`, and
  the file input and output for basis, options, info, run data, presolved
  model and log file, with the options `read_basis_file` and
  `write_basis_file` and the upstream tests of only these; trees are
  unchanged (#416).

- The `EXP` CMake block, the `BEERS_PAD` and `BEERS_LINK_REVERSE` build switches, and the Beers LP
  unit-test parts that need a trace or workload fixture nothing produces (the
  `BEERS_LP_FIXTURE_SOURCE` tests, `workload`, `costwl`, the real-trace factor cases) (#469).
- `CoutSilencer`, which pointed the process-wide `std::cout` at a private
  buffer while the root heuristic pass, the separation-round greedy lane,
  node PADM and the user heuristics' separation-round lane ran, and PADM's
  `quiet` option with its plumbing. Every solver called there is silent by
  its own setting; default-mode stdout and trees are unchanged. Debug output
  moved: PADM's progress lines (`[padm] Improvement round ...`, `Iterate
  ignored ...`) print to stderr under `BEERS_PADM_DEBUG` and nowhere else,
  all `BEERS_GREEDY_DEBUG` lines go to stderr, and `BEERS_PADM_SOLVER_LOG`
  now also applies to the root PADM lanes and prints the `[padm-debug]` dump
  of the root-built instance, which the redirect used to swallow. A user
  heuristic's own `std::cout` output now reaches the log (#476).

### Fixed

- `beers --help` lists every branching rule `-b` accepts and says what
  `-Q 0` does; the README and `solver_options.md` count 22 test-program
  variables; the website no longer scrolls sideways on narrow screens and
  names IPX as the root race's interior point lane.
- `LICENSE.txt` is the plain MIT licence, so GitHub recognizes it; the
  note on the code derived from HiGHS moved to `NOTICE`, installed beside
  it. The citation on the website's Bar staff page carries the solver's
  title and year in place of placeholders.
- Root reduced-cost fixing returns at once when an incumbent found since the
  last root LP evaluation (the complementarity LNS ladder's, say) has left the
  global domain infeasible, as RENS and RINS do; it ran on a copy of that
  domain whose backtrack left its row activities stale, which failed the
  activity check of an assert build and started a pointless sub-MIP (#459).
- A heuristic hook installed in place of the bilevel adapter receives node calls
  at the cadence the solve sets, and `MipHeuristicHook` keeps `runHeuristics` as
  its only member; `BEERS_USERSOL_NODE_FREQ` and `HIGHS_USERSOL_NODE_FREQ` stop
  the run as names that are not a setting (#472).
- A MIP solve with `output_flag=false` no longer prints the `-V`
  `[root-timing]` block or `[async-tree]` line, the `BEERS_NODE_PROFILE`
  summary or the `[lambda-cleanup]` diagnostics to `std::cout`. At
  `-j >= 2` under `BEERS_VERBOSE`, the PADM lanes printed the root-timing
  block from their MIP blocks on two threads at once while the root pass
  held `std::cout` on a string buffer, which corrupted the heap; the lanes
  now also start after the root pass redirects `std::cout` (#445).
- PADM's MIP blocks (`-r mip-lp`, or the exact strong-duality rows) no
  longer spend budgets sized for LP blocks: the work clamp of a block solve
  is also its MIP's LP iteration limit, so a block's root LP stops at it; node
  PADM gives a MIP block no 5x safety margin; and a root run's no-point
  allowance ends at its first point (#428).
- At `-j >= 2` the fallback LP of an all-integer-fixed node and the
  recovery LP now carry their search's worker, so a point they find goes
  to the worker's buffer instead of the serial acceptance from a worker
  thread; the audit of the parallel tree next to the SD capacity cut is
  written out in `sd_capacity_bound.md`, and the `-V` `[async-tree]` line
  counts the capacity cuts that workers add (#434).
- A root strong-duality corner row whose coefficient lies below the
  solver's `small_matrix_value` is now refused unless the drop can be paid
  for over the column's box; before, `addRow` dropped the coefficient, the
  row landed without a postsolve index, and the next restart's presolve
  threw `vector::_M_default_append` (random instance lb02104, `-r mip-lp`,
  literature preset) (#104).
- On models with capacity links (`bilevel_sd_capacity_bounds`) the
  capacity-cut guard also switches off the C5 redundant-pair release
  (`bilevel_presolve_compl_redundancy`), the one existence-based pair rule
  without a proof that it keeps an optimum the capacity cuts keep;
  `beers/docs/sd_capacity_bound.md` classifies every pair feature against
  the cut and replaces assumption (A6) (#417).
- On the upstream ports branch, inequality strengthening returns only valid
  rows: it stops at a cover in which a member's coefficient rounds to zero,
  as for a member whose reduced cost is about 1e-9 times the largest one, so
  `1e5 x0 + 5e-5 x1 <= 1e5` with x1 in [0, 1000] is not turned into
  `0.05 x0 <= 0`; its passes are capped at 1000 per row entry, with a time
  check every 1000 passes (#446).
- On the upstream ports branch, the installed package compiles against the
  Beers C++ API (every included header is installed; ctest
  `beers_install_consumer`), carries the HiGHS, pdqsort and zstr licences,
  build-tree binaries have no empty RUNPATH elements, `-DBUILD_CXX_EXE=OFF`
  configures and builds, and the dead `FAST_BUILD=OFF` branch, the extra
  unit test build and the unset PDLP and QP iteration counts are removed
  (#441).
- On the upstream ports branch, two root solves keep to the solve's limits:
  the plain LP behind the second root-heuristic seed is skipped once a limit
  (time, user interrupt, memory) is reached, and its point is dropped at a
  restart, whose presolve can shift or scale the columns it keeps; the
  analytic-centre interior point solve gets the solve's remaining time, and
  a centre it stopped at the limit is not used (#442).
- On the upstream ports branch, Beers LP clears its basis-repair mark at the
  start of every solve: a repair in a solve that ended by primal pivots left
  it set, and the next warm solve then shifted every large wrong sign of its
  own edits instead of choosing dual phase 1 for them (#440).
- On the upstream ports branch, the log lines about a user solution whose
  duals were re-derived print its objective in the original space, as its
  rejection does; the ports ledger describes what the port of #3313 changed,
  and the comment on `HighsDomain::boundRange` states what it returns (#439).
- On the upstream ports branch, inequality strengthening stops at a cover
  whose coefficients all round to zero, which ran without end when the
  remaining violation was about 1e-9 times the smallest cover coefficient,
  and keeps only the valid steps taken before (#438).
- On the upstream ports branch, presolve ends at the time limit in two
  phases that ran past it: inequality strengthening renormalizes a cover's
  remaining violation before dividing by it, so the quotient is exact and
  a cover cannot get zero coefficients, which kept the loop running with a
  step of zero (a restart presolve of `cvs16r128-89_50_50`), and clique
  extraction from the rows stops at the time limit (`bab2_0_100` spent
  300 s there under `-t 120`, #429) (#430).
- Beers LP shifts the wrong signs that follow a basis repair instead of
  starting dual phase 1, which pivoted the removed column back into the
  singular basis and alternated with the next repair; on the root LP of
  `core2536-691_0_100` this alternation cost up to 58 000 iterations (#361).
- On the upstream ports branch, the tests `beers_floor_during_submip` and
  `beers_floor_during_submip_root` run at seed 9, whose tree finds its first
  incumbent before it goes parallel, so the first guessed-cutoff call no
  longer races the process's own growth to 1 GB under load, and the script
  checks that order (#348).
- On the upstream ports branch, when the strong-duality root block appends
  rows, the rebuilt global domain propagates the cut pool and the conflict
  pool again, including the cuts and conflicts the pools already hold when
  the block runs after a restart, as on develop (#272).
- A cut built on a transformed row keeps its right-hand side in double-double
  from the bound substitution to its reversal, with exact products for every
  term that involves a bound: upstream's large-int-bounds.lp with presolve off
  reaches its optimum 9 at every seed on the upstream ports branch (16 or 12
  at some seeds before), and a test checks it (#265).
- When the completion or the DVS root-LP runs miss the root bound on a model
  with leader/follower twin columns, they run again from the root point with
  each follower twin's value moved onto its leader twin: on the six
  satellites instances they reach the root-bound incumbent on 29 of 30 seed
  runs (0 of 30 before) and close the root on 29 of 30 (8 of 30 before);
  models without twins keep identical trees (#241).
- Row and cut activities form each coefficient-times-bound contribution in
  double-double precision (upstream HiGHS #3184): on integer bounds near
  4.4e18 the rounded contributions made propagation prune the optimum, and
  upstream's large-int-bounds model ended Optimal at 1499 or 2903 instead of
  9; inter-fire trees unchanged, lp-lp and mip-lp B&B time 0.963 and 1.000
  (#231).
- Cuts and domain reductions stay valid (upstream HiGHS #3177, #3179, #3267,
  #3220, #3320, #3540, #3574, #3241 with #3474 and #3481, #3525): redundant
  variable bounds and per-path bound substitutions in the cut
  transformation, huge activities in cut rows and explanations, the last
  member of an equality clique, rounded integer bounds, duplicate size-two
  cliques, the cut-pool age histogram, lurking bounds on huge integer
  bounds, and rows holding a column with an infinite bound now propagate;
  wrong optima of upstream's issue-3170, issue-3171 and integer-rounding
  models are gone, mip-lp branch-and-bound time 0.94 (#225).
- Presolve and postsolve no longer produce the wrong results that upstream
  HiGHS fixed in #3234, #3260, #3268, #3276, #3285, #3290, #3332, #3411,
  #3468, #3248 and #3313: inequality strengthening in extended precision and
  with its small terms kept, valid simple-probing substitutions, kept
  integrality, rounded implied and worst-case bounds, reset implied row-dual
  bounds, and correct duals after postsolve of maximisation LPs and duplicate
  rows; upstream's regression models solve correctly, lp-lp pair-model trees
  change on two instances only (#226).
- Dual proofs, cuts and LP aggregations drop a tiny coefficient only when it
  is negligible over the column's global domain, as KKT reformulations' big
  bounds need (upstream HiGHS #3223, #3507); fixes the wrong optimum of
  upstream's issue-3478 model (#219).
- Stored conflicts propagate when a later bound change activates one of
  their literals, not only when they are added (upstream HiGHS #3571); every
  inter-fire tree changes at unchanged time, lp-lp pair-model trees are
  unchanged (#216).
- Learned conflicts stay valid (upstream HiGHS #3443, #3275, #3196, #3149,
  #3439): the conflict frontier keeps the stronger of two relaxed bounds,
  objective explanations with infinite contributions are refused, bound-chain
  walks stop at the chain's end, a reason is dropped only while the
  explanation stays valid, and an empty last conflict syncs between pools;
  two wrong optima of upstream's regression models are gone (#218).
- MIP starts, user solutions, analytic-centre fixings, feasibility jump and
  IPX follow upstream HiGHS 1.16 (#3135, #3492, #3523, #3556, #3408, #3456,
  #3522, #3269, #3310, #3182, #3185, #3319, #3427, IPX parts of #3513, and
  #3228, #3375, #3428, #3430, #3475, #3576): a feasible start of a model
  presolve calls infeasible closes the gap, the start's objective and user
  solutions are compared in the presolved model (a wrong optimum of
  upstream's issue-3510 model is gone), analytic-centre fixings need a
  centred IPX point, and feasibility jump minimises the objective; mip-lp
  branch-and-bound time 0.98 (#228).
- Presolve is more robust, as in upstream HiGHS #3224, #3261, #3270,
  #3358, #3367, #3385, #3392, #3472, #3520, #3554, #3566 and #3580: floored
  tolerances, no unrecorded column merges, no stale row data or erased
  iterators, finite sides for implied equations, and dual infeasibility
  detection in row presolve (off on models with complementarity pairs); no
  measured tree changes (#227).
- A full `ctest -jN` after a change to the library no longer fails the tests that
  start while `unit-test-build` relinks it: every test requires that build as a
  fixture (#469).

## beers-v0.5.3 - 2026-12-11

### Added

- A random-instance check against an exact brute force (`beers/tools/random_bilevel_check.py`): a fixed panel of 240 small instances in ctest and a 20400-instance panel in the release procedure.

### Changed

- Website: Bar staff drops the Tasters section (benchmark runs and reference machine).
- Website: Brewing history shows the `isdm-benchmark` results of every minor
  release, run on the ISDM cluster, in place of the placeholder `curated-434`
  data, and says where and how its instances were chosen; Bar staff
  acknowledges the support of the Fondation Mathématique Jacques Hadamard
  (program Gaspard Monge).
- The website build checks its exit-code and flag tables against the solver's source, and `beers --help` names the time limit's default (3600 s).
- Website: links that leave the site open in a new tab.
- Website: the Tap list shows the command-line flags first, then the presets and the full option list under its own heading.
- `RELEASING.md` adds a hard-bracket criterion to the acceptance campaign:
  over the instances one release needs 10 s or more for, the time ratio is
  at most 1.05 and no instance is twice as slow, with a five-seed panel when
  the campaign misses it.

### Fixed

- Presolve commits the upper bounds it derives on follower duals exactly.
  It used to add an outward margin, and a fixing, a singleton row, a
  doubleton substitution or a restart could carry that margin into the
  strong-duality root block, which folded the dual into a near-zero row:
  a wrong `Infeasible` or `Optimal`, or a drifted optimum (#367, #397).
- The strong-duality root block keeps the presolved model's matrix
  column-wise when it appends its rows. On a presolved model with fewer
  nonzeros than the appended rows, the matrix turned row-wise and domain
  propagation read it as column-wise: a segmentation fault, or a different
  matrix that could end in a wrong `Infeasible` (#395).
- The serial root probe pass does not start a second pass when one of its
  LPs finds an improving solution. The nested pass re-solved the probe LP
  inside the outer pass's re-solve, which then read a released solution
  vector: a segmentation fault in branch-and-bound (#381).
- Website: exit codes 7 to 9, four tap notes and the root steps of How it's brewed match the solver again; Brewing history names the releases without a benchmark run and folds older release notes.
- Presolve drops the implied row-dual bounds when it releases the last
  complementarity pair, before the dual reductions start. Bounds recorded
  before a complementarity deduction tightened a column could fix a follower
  column wrongly and end in `Infeasible` or a wrong `Optimal` (#367).
- Complementarity propagation measures a row pair against the row's current
  bound. Probing and enumeration inside presolve read the bound the pair was
  registered with, which presolve had moved, and could end in `Infeasible`
  or a wrong `Optimal` (#381).
- Simple probing on an equation reads the implied bounds of its columns before
  it removes the first one. Removing a fixed column reset the implied bounds
  derived from its rows, so a later column was substituted with its weaker
  box, or an infinite one; presolve then cut off the optimum or reported
  `Infeasible` (#381). This also affects plain MIP presolve.
- Presolve keeps complementarity rows out of the integral row scaling with
  rounded sides and of the Chvatal-Gomory strengthening. Both change which
  points leave the row slack; the pair then took a slack row as active and
  the solve ended in `Solve error` with an original pair violated (#381).

## beers-v0.5.2 - 2026-12-10

### Fixed

- A tree node whose LP ends without an optimality or infeasibility verdict,
  and that the re-solves of the node do not decide, is branched on an open
  complementarity pair instead of being closed; both children keep its bound.
  A node with every pair and integer column fixed that the re-solves do not
  decide keeps its bound with every simplex solver, so an exhausted tree
  reports `Unknown` instead of `Optimal` or `Infeasible` unless the incumbent
  is within the optimality limit of that bound.

## beers-v0.5.1 - 2026-12-09

### Changed

- `LICENSE.txt` and `AUTHORS` name the Beers authors, `THIRD_PARTY_NOTICES.md`
  carries the HiGHS licence notice and authors, `CONTRIBUTING.md` describes how to
  contribute, and the documentation names no private paths or machines.

### Removed

- The environment variables `BEERS_CUTUSE_WINDOW`, `BEERS_CUTUSE_MINFRAC`,
  `BEERS_PADM_DUAL_RESOLVE`, `BEERS_HEUR_COMPLETION_UNCAPPED` and
  `BEERS_LP_CACHE_MB` (#339): their default values are fixed in the code,
  and setting one stops the run with an error. Default behaviour is
  unchanged.
- Nineteen internal working notes under `beers/docs/internal/` that hold
  plans, briefs and investigation records without value for an outside
  reader; the references to them are repaired.

## beers-v0.5.0 - 2026-12-09

### Added

- Under `-r mip-lp`, a candidate point is offered first with every costed
  integer column outside the complementarity pairs moved to its cheaper bound
  as far as its rows allow; on the generalized-interdiction family the point
  one relaxed row lower arrives earlier (nine seed-swing instances, ten seeds:
  81 of 90 solved against 76, 0.955 of develop's time; general20-30-10-20-20-7
  1.67). New option `bilevel_candidate_one_opt` (default on, off in the
  literature preset).
- Under `-r mip-lp`, pair models with integer columns run a sub-MIP under a
  guessed cutoff halfway between the dual bound and the incumbent, scheduled
  on the solve's LP work, and restart on a point it finds; seeds whose tree
  found no incumbent below the collapse threshold no longer run for millions
  of nodes (interKP-400-100-4-4, K5050W15.KNP). New option
  `bilevel_guessed_cutoff_submip` (default on, off in the literature
  preset) (#275).

### Changed

- Complementarity RINS takes its pins from the root LP optimum before the
  root cuts instead of the cut-strengthened point, so the cuts no longer
  shrink its agreement with the incumbent; under `-r mip-lp` with root cuts on,
  eight generalized-interdiction instances at five seeds run in 0.71 of the
  time (shifted geomean; median 44 s against 93 s), 40 = 40 solved.
- `measured_negatives.md` records a gate on the root complementarity cuts
  that takes back the root loop's cuts when the loop leaves the root bound
  unmoved: 0.961 of default-on under `-r lp-lp` (121 instances, 5 seeds) and
  1.018 under `-r mip-lp` (96 instances, 3 seeds), with neos-950242_0_100,
  interdiction40-2 and BCPIns_10_9_1.txt_trad.txt_K10 losing what the
  unmoved cuts give them in the tree; it does not ship. The option row of
  `bilevel_compl_root_cuts` cites the 434 census of the cuts on against off.
- `bilevel_strategy_value_cuts` is off by default (the literature preset keeps
  it off): on the 72 instances of network-interdiction/inter-fire (`tree-*`,
  `rndgraph-*`), the family the cuts fire on, the exact strong-duality
  formulation reaches about the same root bound without them; 144 of 144 runs
  solve either way with equal objectives, off/on 0.885 (`tree-*`) and 0.877
  (`rndgraph-*`) in shifted geometric mean (`-r lp-lp` and `-r mip-lp`,
  `-j 1`).
- Under `-r mip-lp`, a guessed-cutoff sub-MIP that ends Infeasible moves the
  next guess above its own, so a refuted guess is not repeated while the
  incumbent and the dual bound stay put; interKP-400-100-4-4 seeds whose
  first guess lies below the optimum solve instead of running into the time
  limit (#296).
- `measured_negatives.md` records two restart rules for the point the
  candidate one-opt improves at node 0 on general20-30-10-20-20-7 (the
  trigger's reference taken before the move, a restart at the end of the
  first root): the cutoff decides nothing new there, the tree size follows
  when a dive finds a point below 300 000, and on 13 trigger instances the
  rules measure 0.985 and 1.062; neither ships.
- Under `-r mip-lp`, once a rebuild has come back unchanged, the incumbent
  restart and the guessed-cutoff restart of a pair model with integer
  columns go ahead only when the better incumbent's cutoff decides
  something (a tenth of the open pairs resolved, counted with one probe
  pass) or the global domain has moved past the model's bounds; otherwise
  the tree keeps the pass's column fixings, and a pass that proves the
  incumbent optimal ends the solve (interdiction45-3 solves 10 of 10 seeds
  instead of 5) (#282).

### Fixed

- The documentation counts the options and `BEERS_*` environment variables
  the code reads, documents `BEERS_PADM_NODE_TRACE` and the test programs'
  `BEERS_TEST_LP_*` variables, and lists every setting of the literature
  preset, including the built-in HiGHS simplex
  (`bilevel_simplex_solver=highs`), on the website as well.
- A start solution given through `read_solution_file` no longer crashes a
  bilevel solve: a complete point that satisfies the bounds, rows and
  integrality is the MIP start, judged on the pairs as well; any other point
  is reported as not used instead of being completed by fixing its discrete
  columns and solving the rest as an LP, which with pairs it is not (#273).
- The complementarity cuts and the strong-duality root rows (aggregated row,
  corners, single-facet projection, McCormick facet sides) sum their
  right-hand sides in double-double with exact bound products and round them
  once, on the side that keeps the row valid; the aggregated row's side also
  pays for the rounding of its coefficients, intersection cuts are scaled by a
  power of two, and the strong-duality link boxes, live and stored, are
  rounded outward. The coefficients of the intersection, bound-product,
  corner and projection rows and of the McCormick facets are rounded to
  nearest (#264).
- The coefficients of the complementarity and strong-duality cuts, of the
  strong-duality template and of coefficient tightening are rounded so the
  row stays valid: each rounding residual is paid on the side over the
  column box, or the coefficient is rounded toward the weaker row, and a row
  whose residual no bound can pay is not built; merged strong-duality links
  require exact proportionality instead of a 1e-9 relative window, and the
  closed-form dual bound is rounded up (#316).
- The strong-duality template keeps a link whose form presolve composes into
  coefficients that are not doubles: the link forms are carried in
  double-double, and each facet, corner and fold rounds its coefficients once
  and pays the residuals over the column box (#316).
- Under `-r mip-lp` at `-j >= 2`, the guessed-cutoff sub-MIP runs on worker 0 only, so no
  pause parks the other workers while a call runs, and a call ends when the tree stops (#278).
- At `-j >= 2` the tree workers test the free-memory floor (`mip_min_free_memory`) after
  each plunge and while idle, so a guessed-cutoff sub-MIP call on worker 0 no longer
  holds the memory-limit stop until it returns (#288).
- At `-j >= 2` a guessed-cutoff sub-MIP call whose presolve or complementarity root probe is
  running when the tree stops (free-memory floor, limits) ends there, within 0.3 s of the floor
  trip on mod010 (#325).
- Presolve of a restart skips the gcd substitution on an integer equation
  with a single column, a complementarity row the singleton-row rule keeps,
  instead of dividing by zero (2AP05-23 under mip-lp at seed 10) (#279).
- At two or more threads a model with integer columns and pairs restarts
  after a large improvement of its incumbent, as it does at one thread:
  checked in the asynchronous tree's pre-phase and at its pauses.  A run
  whose earlier rebuilds came back unchanged no longer stays on the weak
  model for millions of nodes (weish11.dat-50 under mip-lp at four threads)
  (#192).

- When the strong-duality root block appends rows, the rebuilt global
  domain propagates the cut pool and the conflict pool again, including the
  cuts and conflicts the pools already hold when the block runs after a
  restart; it ran without either for the rest of the solve before (#266).
- A cut that complements a column with a bound near 1e10 keeps its right-hand
  side in double-double through the bound substitution and its reversal, so
  rounding no longer makes it cut off feasible points (large-int-bounds.lp
  with presolve off ended at 16 instead of 9) (#233).

- The tests that require the parallel tree to fan out run on instances whose
  trees always reach a second worker at two and four threads, also on a
  loaded machine (#258).
- The four-thread incumbent check test on interdiction45-3 holds the three
  other scheduler threads, so worker 0 processes every node of the
  four-worker asynchronous tree, and the check at a pause no longer depends
  on thread timing; the run is no longer repeated (#299).
- `unit_tests_all` and the LP conformance suite, and the two cut validity
  tests, each run in their own working directory, so `ctest -j` cannot let
  one delete or overwrite the other's files (#321).
- The four-thread incumbent restart test on interKP-400-100-5-5 holds the
  three other scheduler threads like the incumbent check test, so the trigger
  fires at a pause of the four-worker asynchronous tree in every run, without
  depending on thread timing; it runs once (#277, #299).
- The tests of the candidate one-opt (with its off and literature
  controls), the incumbent check, the incumbent trigger, the refuted
  guessed cutoff and the singleton complementarity equation guard (#279)
  run on a constructed model or hand the tree a known point, and show
  their mechanism at 38 to 40 of seeds 0 to 39, where the seed-pinned
  benchmark runs showed it at 1 to 19 (#317).
- The incumbent check and incumbent trigger tests run with the root and
  stock heuristics off, the root route's rebuild after a restart is tested
  on two points handed to the tree, and the refuted guessed-cutoff test and
  its controls run on weish13.dat-50 up to the second call or a count of LP
  iterations; each shows its mechanism at all of seeds 0 to 39 (#317).

## beers-v0.4.0 - 2026-12-04

### Changed

- The strong-duality root block solves its first LP with the corner rows and
  runs the extended formulation only when the aggregated row can add to that
  bound; a single surviving facet per link gives its projection row in closed
  form, and no duplicate aggregated row is added.
- The root LP is re-solved warm across the aggregated strong-duality row,
  from the basis of the block's first LP, instead of solved cold.
- At two or more threads the root LP race also covers the strong-duality
  block's first LP and a root started from its basis when the aggregated
  row was appended after it. Runs with `mip_lp_solver=ipm` and models
  without pairs enter neither race.
- At two or more threads the strong-duality block's extended formulation is
  raced too, after the first LP and before the root; a winning lane's basis
  is re-solved on the formulation's own LP, so the aggregated row can differ
  between runs at two or more threads.
- The solver flow page and the website describe when and how the strategy-value
  cuts are separated, the strong-duality rows in the order the root solves
  them, and the three root LP races.

## beers-v0.3.1 - 2026-12-02

### Changed

- The website's Brewing history shows SGM(10) over all instances, solved
  instances and wrong answers per release, compares any two releases, offers
  every run as JSON and CSV, and checks runs against `website/data/optima.csv`.

### Fixed

- Presolve's dependent-equations search limits its factorization by a
  count of the matrix entries it visits (3.2e9, a few seconds) instead of
  1 % of the time limit in wall-clock seconds (at least 1 s, at most
  1000 s), so the reduced problem no longer depends on machine load or on
  the time limit. This applies to plain HiGHS too: a search that needs more
  than that work, which was allowed up to 1000 s without a time limit and
  36 s at a time limit of 3600 s, now stops and removes no row. When the
  time limit falls inside the search, presolve now stops there instead of
  continuing to its next time check (#229).

## beers-v0.3.0 - 2026-12-02

### Added

- Issue forms, contact addresses on the website and in the README, and a
  `CITATION.cff` that cites Beers.
- The website's Bar staff page names Henri Lefebvre for the benchmark runs.

### Changed

- CI builds a pull request only once it is ready for review and targets
  `develop` or `main`, skips website-only changes, and keeps its compiler
  cache when a test fails.

### Fixed

- Beers LP no longer calls a feasible, badly scaled LP infeasible: before
  its tolerance claim, the recovery chain restarts once from the basis that
  pivots in an entry small only in the scaled LP, with per-column pivot
  tolerances in the factor, and replaces the claim only with a point
  proven feasible at tolP in exact arithmetic; the LP routes report counts
  the restarts (#223).
- The asynchronous restart test repeats its run until a restarted tree has
  fanned out, instead of failing when a restart removes every pair (#234).
- The LP agreement tests against pristine HiGHS 1.15.1 run the built-in
  simplex again; since `beers-lp` became the default simplex solver they had
  compared the Beers LP engine with 1.15.1 and failed.

### Removed

- Superseded switches and code paths (#211, #214): the route controls
  `bilevel_node_lp_cleanup_lane`, `_face_lane`, `_root_resolves`,
  `_mip_trees`, `_dives`, `_heuristic_lps`, `_strategy_cut_lps`,
  `_follower_check`, `_user_duals` and `_repair_lps` (their routes are
  unconditional under `beers-lp`), the HiGHS options
  `presolve_rule_off_allow_all` and `mip_complementarity_branching_rule`
  (the integer selector of the four built-in branching policies; use
  `mip_complementarity_branching_policy` or `-b`, and setting the old name
  stops the run with an error naming them), and the environment variable
  `BEERS_HEUR_ROUND_BUDGETED`, which now stops the run with an error, as
  does `BEERS_HEUR_POOL_FRAC` <= 0. Default behaviour is unchanged.
- `mip_search_simulate_concurrency` no longer takes pair models off the
  asynchronous tree at `-j >= 2`; it keeps its upstream meaning for models
  without pairs. The barrier loop's pair-model ramp deferral, worker cap and
  15-node plunges went with that route (#211, #214).

## beers-v0.2.1 - 2026-12-01

### Changed

- Models with lazy capacity cuts no longer run the existence-based HiGHS
  presolve reductions (except lock-based fixing of untransformed primal
  columns) and symmetry handling; `sd_capacity_bound.md` proves the
  composition for every reduction that still runs at default settings,
  restarts included, under stated assumptions (#187).

## beers-v0.2.0 - 2026-11-30

### Changed

- Pair models with integer columns (`-r mip-lp`): a large incumbent
  improvement restarts the solve while under 0.1 of the tree is pruned (a
  cap chosen on the measuring panel), so the restarted root's
  complementarity probe runs under the new cutoff
  (`bilevel_mixed_pair_restarts`, #186).

## beers-v0.1.1 - 2026-11-30

### Changed

- The release procedure reads the website's hand-written pages against
  the release; the website and `solver_flow.md` now describe Beers LP, the
  `--simplex` flag and its options, and the restarts of the parallel tree
  (#199). No solver source changes.

## beers-v0.1.0 - 2026-11-30

### Added

- Beers LP, the project's own simplex engine, answers the simplex solves of
  the solver object behind a simplex interface (#135).
- Restarts in the asynchronous parallel tree search (#126).
- Node-relaxation interface for the tree search, selected with
  `bilevel_node_relaxation` (#65).
- Every feature switch is a `bilevel_*` solver option; retired environment
  variables stop the run with an error that names the replacement (#63).
- Project website (#97).
- Release procedure in `RELEASING.md`, this changelog, and the website's
  release notes read from it (#167).
- Unit test of the complementarity probe's cap-out miss run on a hand-built
  model, independent of any instance's presolve or tree (#168).
- The version tooling accepts release-candidate tags `beers-vX.Y.Z-rcN`:
  `beers --version` reports `X.Y.Z-rcN`, and CI's version check compares
  `X.Y.Z` with `beers/VERSION` (#174).

### Changed

- The solver is named Beers: files under `beers/`, binary `beers`,
  environment prefix `BEERS_` (#64).
- `UPSTREAM_DIFF.md` names every file the fork adds outside `beers/`
  (#179).
- Solver knobs pruned: dead and duplicate ones deleted, tuning levers folded
  into constants (#62).
- The in-tree LP runs untuned; the LP plugin and the CPLEX backend are
  gone (#60).
- Queued node stacks share one path tree, which cuts memory on deep trees
  (#56).
- Branching and search policy changes, lower propagation and node
  bookkeeping overhead, retired experiment routes removed (#54, #57).
- The literature preset uses node branching (#68) and switches presolve
  complementarity probing off (#84).
- Shorter default output: the preset expansion, implementation budgets and
  synthetic ticks are shown only with `-V` (#70).
- The `mip-lp` relaxation is internal and needs `BEERS_ALLOW_MIP_LP=1`
  (#108).
- The objective clique partition is built faster, with the same result
  (#117, #123).
- `sd_capacity_bound.md` proves that the follower dual bounds the exact
  strong-duality row combines (reachability, closed form, capacity cut,
  C1.d pins) hold at one optimal dual together; the capacity cut after
  presolve dual reductions, symmetry handling and restarts stays an
  unproven sketch. No change in behaviour (#184).

### Fixed

- At `-j >= 2` the log and the solving report state the number of workers the
  asynchronous tree runs (one per thread); they stated one more, the cap of
  the barrier loop (#195).
- At `-j >= 2` every asynchronous tree worker starts under CPU load: the
  scheduler could leave a worker task queued for the whole tree, which then
  ran on one worker; the test `beers_parallel_tree_rule` again requires the
  second worker's nodes in a single two-thread run (#189).
- At `-j >= 2` the asynchronous tree's worker queues count in the solving
  report's `Open nodes` line and in the tree memory limit
  (`mip_max_tree_memory`), which stops such a run as at one thread (#190).
- At `-j >= 2` the nodes a worker hands to its public queue keep the
  prefixes they share instead of a private copy of the whole stack each;
  the asynchronous tree's open-node memory is back to the one-thread
  figure per node (#191).
- Strategy-value cuts no longer remove bilevel-feasible points when the
  gate budget row holds a column that can take budget from the gates: the
  gated-network detector accepts such an idle column only with lower bound 0,
  a follower weight <= 0 and no other follower row (#181).
- Time limit honoured by the SD extended-formulation LP (#79), the objective
  clique partition (#85), symmetry detection (#133), presolve's
  `singletonCol` and `enumerateSolutions` (#139) and `finaliseProbing`
  (#159).
- A node or solution limit is reported as a limit, with bounds (#138).
- SD root rows survive a restart, and postsolve after a restart no longer
  overflows (#72, #75).
- Thread requests are honoured while tick budgets are kept (#73).
- Parallel tree search: the node-heuristic hook runs (#109), the data races
  reported by ThreadSanitizer are fixed (#140), root-probe workers stay out
  of the clique table (#141), each node evaluation uses one upper limit
  (#162), and the loop ends when a worker task was never started instead of
  polling until the time limit (#152).
- Reduced-cost fixing is skipped when the node LP is above the upper limit
  (#134).
- The automatic branching point chooses the face point only with an
  incumbent (#78); the root overlay runs from a root LP of 4 effort seconds
  (#83).
- The mip-lp heuristics are gated on integer leader columns (#115).
- Presolve compares a queued equation re-key with the row's size (#101).
- `writeSolution` with ranging sets up its profiling (#103).
- `HighsHashTree::find_common` fix backported from HiGHS 1.16 (#161).
- Presolve rounds the bounds of integer columns before any reduction reads
  them, and the leader bound tightening rounds the integer bounds it writes;
  three instances were wrongly declared infeasible under `mip-lp` (#166).
- `--help` no longer lists the unreachable exit code 5 (#122).
- An "infeasible or unbounded" verdict is decided on the relaxation before
  the report instead of being reported as Infeasible; new statuses
  "Objective target reached" (exit 9), "Unbounded relaxation" (exit 10)
  and, for a model that solves as a plain LP, "Unbounded" (exit 11)
  (#163).
- Root probe: a forced side the LP refutes within one pivot ends the
  cap-out run and pause instead of counting as a no-op force (#171).
- The cap-out unit test sets the MIP's upper limit to its cutoff, so it no
  longer aborts on a Debug build's assertion (#177).
- The cap-out unit test removes a census file left by an earlier run, so it
  passes on a second run in the same build tree (#178).

### Removed

- The inherited Bazel and Meson builds (#69).
