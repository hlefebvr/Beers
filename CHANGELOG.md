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

- A random-instance check against an exact brute force (`beers/tools/random_bilevel_check.py`): a fixed panel of 240 small instances in ctest and a 20400-instance panel in the release procedure.

### Changed

- Presolve commits the upper bounds it derives on follower duals without an outward margin, so no fixing, substitution or derived bound can carry a margin into the strong-duality root block; the record of margined bounds and the unmargined fix values are removed.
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

- A doubleton equation that substitutes out a dual with a margined upper bound passes the unmargined value on to the stay column, so that the strong-duality root block cannot fold that dual at its margin into a residue row the built-in simplex declares infeasible (#397).
- The strong-duality root block keeps the presolved model's matrix
  column-wise when it appends its rows. On a presolved model with fewer
  nonzeros than the appended rows, the matrix turned row-wise and domain
  propagation read it as column-wise: a segmentation fault, or a different
  matrix that could end in a wrong `Infeasible` (#395).
- Presolve fixes an integer column never at the unmargined value of a dual bound and keeps a singleton row's implied lower bound in that fix; the LP re-solve reads its objective before the rounding adds an incumbent.
- The serial root probe pass does not start a second pass when one of its
  LPs finds an improving solution. The nested pass re-solved the probe LP
  inside the outer pass's re-solve, which then read a released solution
  vector: a segmentation fault in branch-and-bound (#381).
- Presolve fixes or removes a dual whose upper bound it committed with an outward margin at the unmargined value, on every path that fixes a column, so that the strong-duality root block cannot fold a multiplier that is off by the margin into a near-zero row that propagation turns into a wrong `Infeasible` or `Optimal` or a drifted optimum.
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
