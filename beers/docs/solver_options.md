# Beers solver options and environment hooks

Maintained reference for every CLI option and environment variable of
`beers` and the HiGHS fork.  **Keep this list updated**: any
new flag, env var, or bitmask bit lands here in the same commit that
introduces it.

## How to read this file (2026-09-10 rewrite)

Every knob row carries four things before the description:

| column | question it answers |
|---|---|
| **Gate** | what configuration must hold for this knob to reach live code (`default path`, `-C node`/`both`, `-j >= 2`, `bilevel_dvs_seeded=on`, `parallel=on`, a `HIGHS_DEBUGSOL` build, ...) |
| **Exercised?** | has any recorded benchmark run ever used that configuration -- measured against the 157 runs in `bilevel-benchmarks/results/runs.db` (`solver_args` + `env_knobs`), spanning 2026-07-20 .. 2026-09-09 |
| **Verdict** | the MEASURED result on record for this knob or for the mechanism it gates, with the number quoted |
| Values | the accepted values and the default |

"Never set" means the knob name never appears in any run's `env_knobs`.
"Gate never exercised" (**never** in bold) means no recorded run ever reached
the code at all.  Neither is proof a knob is useless -- `BEERS_DEBUGSOL_FILE` has
never been set and is the fork's primary soundness instrument -- but together
with the Verdict column they are what tells the difference between a tool, a
tuning parameter nobody tunes, and a retired experiment that still parses.

### Evidence base and its two blind spots

* `runs.db` has **no build-type column**, so nothing can be said about
  `HIGHS_DEBUGSOL` builds; those rows say "not recorded" rather than "never".
* Ad-hoc measurements quoted in prose (the `-j` parallel numbers, `eil33
  17->9 s`, the 2026-07-09 <=4-core work) are **not** in `runs.db`.  Where a
  Verdict rests only on those, it says so.

### Reviewer's summary -- what the columns actually show

**~190 env names were read by the tree** across ~185 rows (five rows group
closely-related names).  The counts in the table below are the **2026-09-10
audit snapshot** and have not been re-derived since.  Since 2026-11-19 every
feature switch is a solver option ([Feature controls](#feature-controls)) and
about eighty environment variables remain, all diagnostics, test hooks and
the determinism controls; the knob culls of
2026-09-11..14 (`c95adca97`, `90f0ffe0a`) deleted ten knobs and renamed one,
so per-row totals drift by about that much.  The per-row Gate / Exercised /
Verdict columns, not these totals, are the maintained content.
Tombstone rows for deleted knobs are NOT kept here: this file documents what
exists.  (The frozen 2026-09-10 audit snapshot, `env_knob_audit.md`, was
deleted 2026-09-20 once its findings were folded in here; it lives in git
history under `beers/docs/env_knob_audit.md`.)  The record of what was removed and why lives in git history -- search
the log for the knob name, and the commit that deleted it carries the reason
and any measurement behind it.  (The `Removed options` section below is the
one deliberate exception: entries whose measured negative verdict must stay
findable so the experiment is not re-proposed.)

| finding | count |
|---|---|
| live knobs **never set in any of the 157 recorded runs** | **159 of 194** |
| live knobs ever set in a recorded run | 35 |
| ... of those, ever set to a value that is not today's default | 29 |
| rows whose **gating configuration was never exercised at all** | **15** |
| rows carrying an explicit **NEGATIVE** measured verdict | **6** |
| rows carrying an explicit **POSITIVE** measured verdict | 28 |
| rows that are print-only instruments | 36 |
| rows with **no measurement of any kind** on record | 49 |

**The historical 6 with an explicit negative verdict** -- read these first if the goal is
surface reduction; the first four are now removed:

1. Slater dual bounds -- geomean 1.275, 64 slower / 0 faster, plus 29 setup SIGKILLs.
2. IPM initialisation of PADM -- benchmarked slower than cold primal simplex.
3. The node-PADM depth gate -- within noise, losing 2 TL-edge solves.
4. Node re-fires of the rounding polish -- retired in the 2026-07-30 node-heuristic sweep.
5. `bilevel_node_cut_globalization` -- 2.4% SLOWER over 434 (`glob-434`, geo 0.9761).
6. `bilevel_bound_product_cuts` -- root pass causally inert (`rootnobpc-300`, sgeo 0.9991
   over 429), which is why root BPC is now skipped outright.

**The 15 whose gate was never exercised**, by reason:

The following list is the historical audit snapshot, not today's CLI
defaults. In particular, the current `-j` / tree defaults are documented in
the CLI table below; do not infer a serial default from the old audit.

* **UNREACHABLE 2026-09-11 .. 2026-09-21** (5): the parallel tree's
  worker count, its sticky subtree mode and subtree plunge length, and its
  two start delays (seconds and nodes).  **The subtree mode and its plunge
  length were DELETED 2026-09-22**: once
  reachable again the mode livelocked on OR10x250-0.50_1.dat-50 (3.1M "nodes" with
  LP iterations, open-node count and both bounds frozen from 37 s to the
  400 s limit) and gained nothing on OR30x250 (`parallel_tree_search.md`).  These need the HiGHS `parallel` option on, and
  the only route to it from this binary (an environment passthrough of raw
  HiGHS option settings) was deleted on 2026-09-11.  **Reachable again since 2026-09-21**, then
  through a separate driver flag (and `--highs-option parallel=on`) and off
  by default; since 2026-11-19 it is the option `bilevel_parallel_tree`, on
  by default at `-j >= 2` in wall mode.  Every measurement of these five
  recorded before 2026-09-21 was taken through a route that no longer existed
  at the time of the 2026-09 review, so the "+5-16% nodes/s" verdict in
  `parallel_tree_search.md` is unreproduced until re-measured with the parallel
  tree on.
  Since 2026-11-19 the worker count is the automatic `j+1` for pair models
  and the start delays are constants (2 s, 5000 nodes;
  `kParallelStartSecs`, `kParallelStartNodes` in `HighsTreeSearchDriver.cpp`).
* **doubly off-default or inert at the default** (6): the LP-computed
  Slater alpha, the node-PADM minimum depth and the user-solution minimum
  depth (the depth gate is never installed at 0), the user-solution repair
  iteration count (the sentinel `-1` hands the decision to the formula), the
  node rounding time cap, and the low node-cut score floor.
  **None remains since 2026-11-19**: four were removed with their
  experiments (see *Removed options*), the repair iteration count and the
  low score floor with the knob pruning of that date.
* **instruments, reached only through their own tooling** (4): the eager
  capacity-bound switch (removed 2026-11 with the eager capacity provider),
  `BEERS_SD_CAPBOUND_MUT`, the grouped `BEERS_SDTEST_*` row, `BEERS_SDTEST_DEBUG`.
  These are soundness/mutation instruments; "never exercised in a benchmark" is
  expected and is not an argument for deleting them.

**The node-cut question, stated precisely.**  Node complementarity separation
was the **shipped default until 2026-09-09** (`fbd55a518` flipped
`complementarity_node_cuts` from `true` to `false`), so the ~25 node-only cut
knobs were live in **140 of the 157 recorded runs** -- the claim that they were
"never exercised" is not right.  What IS right, and is what the rows record:
`-C node` / `-C both` has **never been passed explicitly** in any recorded run;
no run since the default flip reaches them; and the mechanism they tune carries
an explicit negative -- removing node separation entirely (`nonodesep-300`) was a
small aggregate WIN (351 = 351 solved, sgeo(10) 2.68 v 2.75), and `globonly-300`
priced the local rows at "worth ~-0.3% = nothing", with trees growing almost
everywhere while wall clock did not follow.

**Deliberately keep despite never being set:** `BEERS_DEBUGSOL_FILE` (the fork
binary's only route to the debug-solution machinery), `BEERS_COMPL_CUT_CHECK_SOL`
(cut-validity checking, works in a normal build), `BEERS_SD_CAPBOUND_MUT` and the
`BEERS_SDTEST_*` probes (a bound that cannot be scaled cannot be proven binding),
`BEERS_DETERMINISTIC` and `BEERS_TICKS_PER_SEC` (default-ON; the `=0` arm is the only
way to A/B wall clock against work budgets), and the upper- and lower-level
presolve rule switches (the only ablation that layer has; since 2026-11-19 the
options `bilevel_presolve_upper_level`, `bilevel_presolve_lower_level` and
`bilevel_ll_*`).

## `beers` CLI

Usage: `beers -i <instance> [options]`

| Flag | Long form | Default | Meaning |
|---|---|---|---|
| `-i <path>` | `--instance` | (required) | Instance path without file extension (`.mps.gz` + `.aux`) |
| `-t <secs>` | `--time-limit` | 3600 | Time limit in seconds |
| -- | `--check-follower-unboundedness` / `--no-check-follower-unboundedness` | on | Shorthands for `-o bilevel_follower_unboundedness_check=on` / `=off` ([Feature controls](#feature-controls)), appended to the option list in place: when both flags are given, the last one wins. The C++ solver API: `Options::check_follower_unboundedness(bool)` appends the same setting |
| -- | `--follower-unboundedness-time-limit <secs>` | 1 | Nonnegative finite nominal budget for the whole enabled check. In deterministic mode it converts to backend work with a deterministic structural admission charge; only the global wall deadline bounds scans/construction/validation. In wall mode it bounds phase wall time. Both modes retain the total deadline including instance loading. 0 is not an off switch: the check runs with no budget and reports `inconclusive: check budget exhausted` (the off switch is `--no-check-follower-unboundedness`). Exhausting this budget is inconclusive; exhausting the total budget reports Time limit (exit 3). Auxiliary presolve is on and its threads follow the effective main setting, including `--highs-option threads=...` |
| `-b <rule>` | `--branching-rule` | `max-product` | Complementarity branching rule: `max-product` (default; score = `\|s\|·\|λ\|`, the complementarity residual), `pseudocost`, `probe` (probe-seeded pseudocost), `maxminviolation` (argmax over pairs of `min(\|s\|,\|λ\|)`). **Documented negatives (2026-07-08):** `pseudocost`, `probe`, and `maxminviolation` all measured *worse* than `max-product` on the interdiction/general family (e.g. general20-20-10-20-20-4: 1172 nodes for max-product vs 14k pseudocost / 98k probe / 122k maxminviolation; ~parity on bmilplib). The product rule is the complementarity residual and discriminates finely; `maxminviolation` discards magnitude and ties coarsely, `pseudocost` (seeded or not) is a poorly-matched signal for complementarity. `probe` requires `bilevel_root_probing` on; its seed store is built only when selected. Kept as opt-in knobs; `max-product` stays the default <br>Each rule is a registered `ComplementarityBranchingPolicy` (`beers/mip/HighsComplementarityBranching.h`); `--highs-option mip_complementarity_branching_policy=<name>` selects any registered policy by name (empty = the `-b` / `mip_complementarity_branching_rule` choice; an unknown name warns and falls back to it) |
| `-C <mode>` | `--cut-mode` | `root` | Shorthand for the two cut options ([Feature controls](#feature-controls)): `none` = `bilevel_compl_root_cuts=off` + `bilevel_compl_node_cuts=off`, `root` = on + off (the defaults), `node` = off + on, `both` = on + on; appended to the option list in place, so a later `-C` or `-o` wins (a `-C none` before a `-C root` used to keep the cuts off). An unknown value warns and changes nothing |
| `-j <N>` | `--threads` | 1 | Thread count for the HiGHS scheduler. `-j` takes counts of at least 1 (smaller values run one thread). **`threads = 0`** (a raw `-o threads=0`, or `Options::threads(0)` from the C++ API) is HiGHS's automatic count: it is resolved before anything else is derived from the count, to the size of the scheduler the calling thread already belongs to, else to half the hardware threads rounded up (1 when built with `HIGHS_NO_DEFAULT_THREADS`). The banner prints `Threads  N (automatic)`, and the tree switch, the root lanes and the `Deterministic` row follow N. The count ignores the CPU affinity: under `taskset` give an explicit `-j`. **Raw `threads` overrides are resolved before automatic tree scheduling; explicit raw `parallel` settings take precedence over the automatic tree switch.** **Thread count and budget units are independent: tick budgets remain on by default at every `-j`. At `-j >= 2`, parallel scheduling is enabled and the run is not deterministic. `BEERS_DETERMINISTIC=0` explicitly selects wall budgets; it is not required for parallel execution.** **At `-j >= 2` (default path, 2026-09-25):** the **parallel tree** (asynchronous loop for pair models, see `bilevel_parallel_tree`), the **parallel root probe** (all `-j` threads whenever the pass is LP-backed, has >= 64 pairs and the branching rule is not `probe`; pass-level effort gates) and the **root LP race** (`bilevel_root_lp_race`: dual simplex vs IPX/HiPO lanes) are on. There is no in-tree probing at any `-j` (see Removed options). The root heuristic chain is the same serial chain at every thread count (greedy completion, polish, PADM, alternate seed); at `-j >= 2` the **root PADM lanes** (`bilevel_padm_lanes`) run beside it -- one cold PADM twin at `-j 2`, two at `-j >= 3` -- and add their own rows and candidates next to the chain's (inject_best keeps the best). The lanes never write chain state and leave the chain's engines and order unchanged, but its outcome can still move: padm-root's cap through the completion's wall draw under lane contention, `chain_stop`, the DVS (lane) walk and CLNS from a lane point (on 18 check instances the chain's rows were identical). The root probe and the root LP race do not match `-j 1`. Confirmation 2026-09-25: `pwork-j1-300` 352 solved = `perffronts-300`; `rootrace-pd2-j4-300` 354 solved. **Two `-j >= 2` defects fixed:** auxiliary `Highs` instances pinned `threads=1`, which `Highs::run()` rejects under a larger scheduler (the SD EF row and every λ-cleanup LP ran dead; the SD probe and EF, the λ-cleanup LP and the certification repair LP now run on the LP interface with `LpThreads::kSerial`, which the HiGHS backend applies at each solve as `threads` = the calling thread's scheduler size (`auxiliarySolveThreads()`, 1 off-scheduler) and `parallel = off`), and root PADM once started with no point in hand while greedy ran on a side lane (air04-0.1: 396 s of 400 s in root PADM), fixed by running greedy first |
| -- | `--serial-tree` | -- | Shorthand for `-o bilevel_parallel_tree=off` ([Feature controls](#feature-controls)) |
| -- | `--parallel-tree` | -- | Shorthand for `-o bilevel_parallel_tree=on`, the default (see `bilevel_parallel_tree`).  From 2026-11-23 to 2026-11-27 naming the parallel tree kept it on a model with pairs and integer columns, which otherwise got the serial tree (the interim rule of issue #82, deleted) |
| -- | `--memory-limit <GB>` | -- (no cap) | **Added 2026-10-18.** Deterministic cap on the open-node storage estimate (`mip_max_tree_memory`, see "HiGHS options added by the fork"); the solve stops with status `Memory limit reached` (exit 7) and reports the incumbent and bounds. Independent of it, the live available-memory check (`mip_min_free_memory`) is always on; the normal banner shows an explicit `Tree memory limit`; `-V` also reports the live check. Use the cap for reproducible benchmark runs |
| -- | `--seed <n>` | 0 | **Added 2026-09-21.** HiGHS `random_seed` for the main KKT model (0 = HiGHS default, row not printed). On pair models the seed reaches the tree only through the simplex tie-breaking, i.e. which vertex of the degenerate optimal face the node LP returns; that alone is the measured 2.7x node-count spread across seeds, so any A/B on a pure-pair model needs several seeds. Replaces the culled route that passed `random_seed=N` through an environment variable of raw HiGHS option settings |
| `-o k=v` | `--option k=v`, `--highs-option k=v` | -- | **Added 2026-09-21 (`--highs-option`); `-o` / `--option` and the feature controls added 2026-11-19.** One solver option for the main KKT model: a feature control (`bilevel_*`, [Feature controls](#feature-controls)) or any HiGHS option. Repeatable; the settings form one ordered list (the preset's settings first, then the command line's in order, `--options-file` in place), and the last setting of a name wins. The list is applied LAST in `configure()`, so it overrides every driver-set value; the feature controls are resolved from the same list before the bilevel presolve. HiGHS parses the string into the option's type and an unknown name or bad value (a bool other than on/off/true/false/1/0, a mask out of range) is a usage error (exit 1), reported before the banner and the instance load. A stock option here is a measurement passthrough, not a tuning surface -- e.g. `mip_search_simulate_concurrency=true` runs the parallel round structure serially (deterministic tree-growth measurement), `mip_best_bound_node_interval=N`; normal output shows final effective user overrides under `Overrides`, except settings already described by a dedicated row such as `Branching` or `Threads`; `-V` expands options and feature controls |
| -- | `--options-file <path>` | -- | **Added 2026-11-19.** Option settings from a file in the HiGHS options-file format: one `name = value` per line; blank lines and comment lines (`#` as the first character after any spaces or tabs) are skipped. The settings take the file's place in the command-line order, so a later `-o` overrides them and an earlier one is overridden. A malformed line or an unreadable file is a usage error (exit 1) |
| -- | `--preset <name>` | -- | **Added 2026-10-07.** A named configuration from `beers/app/presets.cpp`: a list of option settings (one `{"name", "value"}` line each; until 2026-11-19 a list of environment knobs and an implied `-C`), placed in front of the command line's settings. An explicit setting of the same option (`-o`, a shorthand such as `-C`, an options file) beats the preset, and the banner row `Preset` names it. Normal output omits the preset expansion and shows effective user overrides relative to that preset; `-V` expands it in the `Features` block and marks its controls `(preset)`. Unknown names are a usage error (exit 1). **`literature`** = the literature-only setup of `litbase-cnone-300`: the option settings in the `literature` column of the [feature-control table](#feature-controls) -- root and node PADM as the only heuristics, no root probing (so neither its reduced-cost fixing nor leverage branching), no pair propagation, no reduced-cost tightening, no dual clean-up and no lambda probing, SD corner rows only (no EF row, no exact SD row), no strategy-value cuts, no pair restarts, no complementarity cuts (`-C none`), no user-solution dual repair (it needs the clean-up structure, which the old clean-up switch removed with the clean-up); every interface LP is solved by the in-tree HiGHS LP solver (pristine 1.15.1 plus work counters, three correctness fixes and the bilevel/MIP functionality, [untuned_lp_side.md](untuned_lp_side.md)); the preset also sets `mip_complementarity_branching_point=node` to use the node LP point and exclude the Beers face-canonical selector (added 2026-11-20; older literature runs used the `auto` default). ctest `beers_presets_documented` requires the preset to match the `literature` column of the feature-control table, in both directions; `beers_general20-20-10-20-20-4_preset_literature_highs_bnb` checks the banner and that PADM is the only root heuristic |
| -- | `--no-builtin-root-heur` | off (built-ins on) | Shorthand for `-o bilevel_root_heuristics=off` ([Feature controls](#feature-controls)); the C++ API `Options::builtin_root_heuristics(false)` appends the same setting |
| `-p <mode>` | `--presolve` | `choose` | HiGHS presolve for the main KKT model: `on` \| `off` \| `choose`. **Added 2026-09-20**: `off` is the supported route to original-column-space debugging (`BEERS_COMPL_CUT_CHECK_SOL`, presolve A/B, `reference_optima.txt` cross-checks) -- the environment knob that used to serve this was culled 2026-09-11, which had left the cut checker unreachable in practice. Exercised by `beers_unit_cut_validity` in ctest |
| `-V` | `--verbose` | off | Enable HiGHS log output for the HOST solve (shows the "Complementarity presolve" kept/dropped tables per presolve round, MIP display lines), PLUS every bracket-tagged `[tag] ...` diagnostic line. **Widened 2026-09-20:** the default log carries the phase summaries only (`Read instance in ...` + the two level lines, the two presolve blocks, `KKT model built in ...`, `Extended formulation solved in ...`, root/tree/report), and `-V` is the single switch that puts the per-mechanism detail back: `[structure]`, `[sd-root-agg]` (template, coverage, vacuity margin, EF iteration counts, appended-row census), `[strat-cuts]`, `[greedy-root]`, `[round-node]`, `[padm-root]`, `[lambda-derived]`, `[sd-capbound-lazy]`. One predicate, `util::beers_verbose()`, gates all of them. **Scoped 2026-09-14:** it no longer reaches PADM's two block LPs. It used to, via `padm_opts.verbose` -> `configure_models()`, which printed a full HiGHS solve banner per ADM iteration per block -- `exp-1-500-5-5_50_50` produced a 37 MB log containing 65205 copies of one banner line, and across the results archive `-V` runs averaged 64.8 MB against 3.5 MB without it (30 dirs / 1.94 GB vs 108 dirs / 0.38 GB, i.e. 84% of 2.3 GB was this one flag). Every other internal solver was already silent (greedy hardwires 0, rounding has its own `debug_` gate). For PADM block logging use `BEERS_PADM_SOLVER_LOG=1`, which is applied later in `build_models()` and still wins |
| `-P <mode>` | `--padm` | `improve` | PADM: `off` means no PADM, the shorthand for `-o bilevel_padm_root=off -o bilevel_padm_node=off` (appended to the option list in place, so the last `-P` wins and a later `-o bilevel_padm_node=on` keeps node PADM); a mode, `first` (stop at first bilevel feasible point), `stationary` (run to a partial minimum) or `improve` (objective-cut improvement rounds; falls back to `stationary` behaviour for nonlinear UL objectives), sets the root stopping mode and appends `bilevel_padm_root=on` and `bilevel_padm_node=on` (so `-P off -P improve` runs both, and `-o bilevel_padm_node=off` has to come after `-P`). An unknown value changes nothing |
| `-Q <v>` | `--padm-penalty` | 0 (auto) | Initial PADM penalty parameter. 0 = auto (default): the ROOT run opens at the standalone value **1** and, if that attempt dies in the penalty-stall give-up without a feasible point (~8 ADM iterations, measured on xuLarge1000-2/-10; a run without a point stops at the stall since 2026-11-16, heuristics.md "PADM penalty stall"), restarts once from the scale-aware value `64 * max(1,‖cu,du‖∞) / max(1,‖dl‖∞)`; node-level PADM always uses the scale-aware value (node re-seeds are near-complementary, where the low ramp only stalls). Root-only probes 2026-08-09 (95 mixed-integer + 45 interdiction-family instances): the low open fixes the entire rndgraph/tree root-gap pathology (411%→0.7%, 1338%→13.5%, four instances to 0%) and is neutral-to-better on 93/95 mixed-integer instances; the scale-aware fallback recovers the 2 stall failures. A nonzero value pins every attempt to exactly that penalty (no restart) |

**The relaxation is `lp-lp`, not a user choice (2026-11-26, issue #105).**
`-r`/`--relaxation` is no longer in the help or in the table above.  An
explicit `-r lp-lp` is still accepted and changes nothing (the evaluation
harness passes it); any other value but `mip-lp` is a usage error (exit 1,
`Invalid relaxation mode (-r): '<value>' (lp-lp is the only relaxation)`;
until 2026-11-26 an unknown value meant `lp-lp` silently).  The last `-r`
wins, and it is checked after the whole command line, so `--help` and
`--version` still print.  `-r mip-lp` (the leader keeps its integrality) is
**internal and experimental**: no run in `runs.db` (the evidence base above)
uses it, it has no primal heuristics when the leader has integer columns
(issue #104; a leader without them makes it the `lp-lp` model, and the
heuristics run), and it has known
base-solver bugs (one more found 2026-11-27: eilB101_0_100 at `-j 4`
crashes in the root evaluation after a restart, issue #125).
It runs only with the internal switch `BEERS_ALLOW_MIP_LP=1`
([Diagnostics and internal transport](#diagnostics-and-internal-transport));
without it the command line exits 1 with `Error: -r mip-lp: the mip-lp
relaxation is internal and experimental ...` before the instance load.  The
C++ entry point, the `KktReformulation` constructor, throws a
`DefaultException` with the same message for `RelaxationMode::MIP_LP`, and
refuses `RelaxationMode::NONE` (or any value other than `LP_LP` and
`MIP_LP`) whatever the switch says: the KKT reformulation needs a continuous
follower, and every later test of the mode is `== LP_LP`, so NONE would
otherwise run as `mip-lp`.

### Which CLI configurations have ever been benchmarked

Same evidence base as the knob rows: the 157 runs in
`bilevel-benchmarks/results/runs.db`.  The gate columns throughout this file
lean on these four facts.

| configuration | recorded runs | consequence for the knob rows |
|---|---|---|
| `-r lp-lp` | 157 (156 explicit + 1 with no `-r`) | -- |
| `-r mip-lp` | **0** | internal since 2026-11-26 (`BEERS_ALLOW_MIP_LP=1`, above). The structural `mip-lp` path (leader keeps its integrality, `relax_all_vars` starts at `ul_num_primal_vars`) has no run in `runs.db`; later campaigns outside it did run it (the 2026-11-22 branching-point campaign, `BEERS_FACE_CANON_*` row). It also *reduces* heuristic reachability: `KktReformulation::setup_root_heuristics` disables greedy, rounding, root and node PADM, DVS and user heuristics under `mip-lp` when the leader has integer columns (since 2026-11-27, issue #104: a leader without them gives the `lp-lp` model, and the heuristics run) |
| `-j 1` | 157 (132 explicit + 25 defaulting) | **no recorded run has ever used `-j >= 2`**, so the `-j >= 2` code paths have never run under measurement |
| `-C` absent | 144 — of which **140 pre-2026-09-09 ran node separation** (the then-default) and 4 post-flip ran root | the ~25 node-only cut knobs WERE live, for most of the DB's history |
| `-C root` | 6 explicit (+ the 4 post-flip defaults) | the five root-touching cut knobs are covered |
| `-C node` / `-C both` | **0 explicit, ever** | -- |
| `-C none` | 7 | -- |
| `-P improve` | 6 explicit (+ 150 defaulting to the same) | `-P off` / `first` / `stationary` have **never** been benchmarked |
| `-Q <v>` | **0** | the pinned-penalty arm has never been benchmarked; only the auto policy |
| `-b <rule>` | **0** | every recorded run used `max-product`. The documented negatives for `pseudocost` / `probe` / `maxminviolation` are the ad-hoc 2026-07-08 measurements quoted in the `-b` row, not `runs.db` entries |
| `-V` | 39 | this is the only route to `BEERS_VERBOSE` |
| `-t` | 300 (124 runs), 600 (15), 30 (10), 60 (7) | -- |

### Exit status

Until 2026-09-09 every non-throwing path returned 0, so a harness could not
tell a proven optimum from a wall-clock timeout, an infeasible model or a
numerical failure — it had to parse the report, and a run that produced no
report at all looked the same as one that solved. `main` now maps the solver's
`StatusCode` (`beers/app/RunBeers.cpp`, `exit_code_of`):

| Code | Meaning |
|---|---|
| 0 | proven optimal (also `-h`) |
| 1 | run produced no result: usage error, unreadable/missing instance, exception |
| 2 | proven infeasible — a valid result, not a failure |
| 3 | time limit reached; an incumbent may or may not exist |
| 4 | numerical trouble, or any `MIPSolverExitCode` outside the handled arms (today: an objective target or bound, `USER_OBJ_LIMIT`; an iteration limit; `UNBOUNDED`; HiGHS `kNotset` or `kUnknown`) |
| 7 | memory limit reached (live available-memory check or `--memory-limit`); the incumbent and bounds are valid, an incumbent may or may not exist |
| 8 | **Added 2026-11-27.** node or solution limit reached: one of the raw HiGHS options `mip_max_nodes`, `mip_max_leaves`, `mip_max_improving_sols` or `mip_max_stall_nodes` stopped the search (status `Solution limit reached`, `StatusCode::SOLUTION_LIMIT`: HiGHS reports all of them as `kSolutionLimit`); the incumbent and bounds are valid, an incumbent may or may not exist. Until 2026-11-27 such a run fell into code 4 and the Solver API reported `Numerical trouble` with incumbent `inf` and bound `-inf` (issue #136) |
| 5, 6 | not currently produced; they exist to keep `exit_code_of` exhaustive (`SUBOPTIMAL` is never assigned, `INPROGRESS` is always overwritten) |

Scripts that only test `$? == 0` keep working, with one deliberate change: a
time-limit run used to report success and now reports 3. Anything reading the
status must therefore treat `{0,2,3,4,7,8}` as "the solver ran and reported" and
only 1 / 128+n as "no result" — `beers/check/ab_compare.py` does exactly
that, and a bare `!= 0` there would relabel every time-limit run `EXIT-3`.

## Feature controls

**Added 2026-11-19.** Every feature the solver can switch off has one
control: a solver option named `bilevel_<feature>`, set with
`-o name=value` (`--option`, `--highs-option`), in an `--options-file`, by a
`--preset`, or through the C++ API (`Options::add_highs_option`,
`Highs::setOptionValue`). The controls are ordinary HiGHS option records
(`beers/core/feature_controls.{h,cpp}`, a base of `HighsOptionsStruct`),
so every copy of the options carries them: sub-MIPs see the parent's
values, and two solves in one process can differ. A `bool` control accepts
`on` / `off` (or `true` / `false`, `1` / `0`); a `mask` control is an
integer whose bits are listed in its row, `0` = off, other values refused.

Normal output reports the preset once and shows final explicit settings that
change it (or the defaults when no preset is selected) under `Overrides`.
Settings already represented by dedicated rows, such as the branching rule
and branching point, threads, PADM mode and complementarity cuts, are not
repeated as raw options. Inactive defaults and preset features are omitted;
an explicitly enabled feature that cannot act gets a concise `Notice` with
the reason. `-V` retains the expanded `Features` block: nondefault values
with `(preset)` / `(explicit)` sources, `all defaults` when appropriate,
and grouped `no effect (needs X)` / `no effect (one thread)` explanations.
The dependencies are declared in `feature_controls.cpp`.

When instance analysis overrides a control, the reformulation block still
reports it (`bilevel_derived_dual_bounds forced on (exact SD row certificate)`).
The `Env knobs` row and `[config] features` expansion are verbose-only.

### Normal and verbose reporting

The normal header prints `Deterministic yes` or `no` and the effective thread
count; if deterministic scheduling reduces a request to one thread, the
Threads row explains it. `-V` adds the backend-work budget policy. Repeatability
retains the scope in [determinism.md](determinism.md), including the global
wall deadline; the shorter label is not a stronger guarantee.

The default follower-unboundedness budget is omitted from the normal header.
Disabling the check or choosing a nondefault budget is reported; `-V` also
shows the default allowance. A nominal work second is a policy work budget,
not a wall second: at the default `BEERS_TICKS_PER_SEC` it represents 2.1e8
work units. The presolve `Unboundedness` outcome carries its own elapsed
wall time on the same row, including an early bypass. The auxiliary check's
`LP threads` scheduler diagnostic is verbose-only.

Phase-result rows use a trailing dimmed `(0.06s)` for elapsed wall time.
Root LP iterations remain next to the objective, with their elapsed time in
that separate suffix. SD remap/probe/EF and IPM/crossover timing breakdowns
are verbose-only; the normal SD row shows total remap/derivation wall time.

The final normal report keeps LP iterations, cuts and the solve outcome.
Synthetic ticks, nonzero LP-iteration categories and final heuristic call
counts are verbose-only for Beers. Iteration categories follow `LP iterations`,
not `Synthetic ticks`; they are not a partition of the tick count. The root
heuristic objective/time table remains in normal output; verbose final counts
also cover node PADM and user heuristics. Ordinary HiGHS reporting is preserved.

**Parallel controls in a one-thread run.**  An explicit `on` of a parallel
control when the run has one thread (`-j 1`, or deterministic mode, the
default) is a usage error (exit 1) that names what would enable it; `off`
is always accepted, so the literature preset's `bilevel_padm_lanes=off` is
fine.  The test hook `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the lanes at
one thread and accepts an explicit `bilevel_padm_lanes=on`.

**Retired environment variables.** Each variable in the Replaces column
of the table below is no longer read: setting one stops the run at startup
(exit 1) with an error that names the option. The variables listed after
the table were removed without a replacement, when an earlier clean-up
fixed their value in the code or deleted their code; setting one stops the
run (exit 1) with "removed and its value is fixed in the code; unset it".
Both lists are the ones in `feature_controls.cpp`, so an old script cannot
measure the defaults by accident. The same check guards a model with
complementarity pairs that a program solves directly through `Highs::run`
(pairs added with `Highs::addComplementarityPair` /
`addComplementarityRowPair`): the solve logs the same messages as errors
and returns `HighsStatus::kError` with model status `Solve error`. A model
without pairs is not checked. Any other environment name that older
notes or scripts mention is not read and is ignored without an error. The
table and that list are the only places in this documentation that name
retired variables.

ctest `beers_unit_feature_controls_docs` checks this table against the
registered options (name, type, default and the Replaces column) and the
list of removed variables after it against the registry's list, with its
count; `beers_presets_documented` checks
the presets' settings against it; `beers_unit_feature_controls_options`,
`_retired`, `_highs` and `beers_feature_controls_cli` test the mechanism.

| Option | Type | Default | `literature` | Replaces | Gate | Exercised? | Verdict | Meaning |
|---|---|---|---|---|---|---|---|---|
| `bilevel_lambda_probing` | bool | on | off | `HBS_LAMBDA_PROBE` | default path, pair models, tree nodes only (not heuristic searches, not sub-MIPs) | motherbase sweeps of branches `lambda-probe-pins` / `lambda-probe-review` (2026-10-03, with the clock-based gates of the review's `cand` arm); the work-based gates: curated 434 runs `lprobe-det-300` and `lprobe-backoff-300` (2026-10-04, `=1`): 352 = 352 solved, common sgeo(10) 2.22 vs `repairwarm-clns1-300` 2.43, 0 objective disagreements | **POSITIVE on lift / held-out OR+interKP, NEUTRAL elsewhere** (clock-based `cand` gates, motherbase lp-lp `-t 120`, 3 seeds, seed-paired vs the same binary with the knob off): lift wall 0.69 / nodes 0.30, held-out OR+interKP wall 0.90, 2AP / nolift / nosd neutral, 0 soundness flags. **Caveat (OR):** the probe removes the CHEAP nodes and the simplex work is conserved (LP-iteration ratio OR 0.885, interKP 1.034 in the phase-2 sweep), so the wall saving is the per-node overhead of the removed nodes. On the OR time-limit instances the yield gate now keeps the dual bound at the limit mostly neutral (the earlier probe left it worse in 22 of 30 runs); OR5x250-0.25 is still −0.9 %. Work-based gates vs the clock-based ones (Mac dev set, 12 instances x 3 seeds, OR30x250 under a 15000-node limit): nodes OR 0.95 / general 1.01 / interKP 1.00 / 2AP, nosd, plusBCPIns, mushroom-best 1.00 (geo), pins within 1 %; probe time interKP 0.63x, mushroom-best 0.07x (the clock gate spent ~3.5 s in 4232 deep probes over its 4 nodes, the work gate 2 deep probes and ~0.3 s), OR30x250 1.15x | At every tree-node evaluation with an optimal node LP, the dual-side child of every pair the LP violates (primal member slack, dual member nonzero, both sides still open in the node) is probed by DOMAIN PROPAGATION alone: `lambda_i <= 0`, propagate, undo. A probe proved infeasible means every point the node admits has `lambda_i > 0`, so the pair's primal member is pinned node-locally (the pair branching's primal-tight child) and the node is re-evaluated; a domain left infeasible is pruned as bound-exceeding (the local bounds are cutoff-conditional). Pins are applied after the pass's last probe; the re-evaluation does not observe the parent's branching inferences again. Fixed cost controls, each only skipping or stopping probes: tier-1 read-only row check (`HighsDomain::upperBoundChangeInfeasible`); one propagation round per probe, continued to the fixpoint while deep probing pays (decayed deep work per deep refutation at most **8** mean node LPs, decay 0.9998 per deep probe) or is cheap (all deep work so far below **10 %** of the node LPs' work); every 16th evaluation may spend 1.5 node LPs to keep measuring (1 before the 2026-11-15 unit change); skip a child of the last fully probed node when no pair dual column changed; yield gate: once the decayed pins/probe falls below **0.01** after **20000** probes while the probe's work exceeds **5 %** of the node LPs' work, probe only every 16th evaluation, an interval that doubles after every gated probe that pins nothing (cap **256**) and returns to 16 on any pin (since 2026-11-15 a gated evaluation probes at most **256** candidates, a window that rotates through the pairs from one gated evaluation to the next) -- on the zero-pin OR time-limit instances the gated exploring evaluations were ~95 % of the probe time, and the backoff cuts it 2.5-9x on 5 of 6 (Mac, lp-lp `-t 120`; OR30x100-0.25 re-opens the gate and stays at ~5 s) with the dual bound at the limit equal or better on all 8 OR time-limit instances tried, while every instance the gate never closes on is unchanged bit for bit. Every gate counts deterministic WORK, never the clock: probe work is `HighsDomain::getScanWork` (the row entries propagation touches: matrix entries of activity updates, application and undo, plus the entries of every row and cut `propagate()` scans, with each complementarity pair examined weighted as 7 entries) plus one unit per pair scanned, node-LP work is simplex synthetic ticks x **0.4** (2026-11-15: the median over the deep-gate study's 13 probe cells of probe work per wall second over native node-LP ticks per wall second, per cell 0.22-0.88; until 2026-11-15 the unit was `getPropWork`, which books a scanned row as one unit, with x 0.1). Runs reproduce from the seed: 3 runs of the 36 dev-set runs identical in every probe counter, node count and LP iteration. Soundness: DebugSol-validated with root heuristics off (pins made while the debug solution is live, none excluding it), with a temporary sabotage pin confirming the check fires (the hook was removed 2026-10-04) |
| `bilevel_presolve_upper_level` | bool | on | – | `HBS_UL_PRESOLVE`, `HBS_UL_FBBT` | default path | never set in any of the 157 recorded runs | no isolated A/B; the layer as a whole is covered by `ctg-paper-baseline-ll-presolve` | Master gate of the upper-level presolve (`ul_presolve.h`); `=0` early-returns before any rule |
| `bilevel_presolve_lower_level` | bool | on | – | `HBS_LL_PRESOLVE` | default path | never set in `runs.db`; **ctest sets `bilevel_presolve_lower_level=off`** in the C1 equivalence arm | the layer's payoff is recorded per rule (see `bilevel_ll_dominated_bounds`, the +10 solved win) | Master gate of the whole C1 lower-level presolve (`ll_presolve.h`); `=0` early-returns before any rule. Previously mentioned only parenthetically inside `bilevel_ll_dominated_bounds`'s row |
| `bilevel_ll_duality_fixing` | bool | on | – | `HBS_LL_DUALITY_FIX` | default path (sub-gate of `bilevel_presolve_lower_level`) | never set in any of the 157 recorded runs | no isolated A/B | LL duality fixing (`duality_fixing` in `ll_presolve.h`) |
| `bilevel_ll_dead_rows` | bool | on | – | `HBS_LL_DEADROWS` | default path (sub-gate of `bilevel_presolve_lower_level`) | never set in any of the 157 recorded runs | no isolated A/B | LL FBBT rows/bounds rule (`fbbt_rows_and_bounds` in `ll_presolve.h`) |
| `bilevel_ll_elastic_chain` | bool | on | – | `HBS_LL_ELASTIC` | default path (sub-gate of `bilevel_presolve_lower_level`) | never set in any of the 157 recorded runs | no isolated A/B | LL elastic-chain rule (`elastic_chain` in `ll_presolve.h`) |
| `bilevel_ll_dominated_bounds` | bool | on | – | `HBS_LL_DOMBOUND` | default path (sub-gate of `bilevel_presolve_lower_level`) | never set in any of the 157 recorded runs; ctest exercises the master gate (`bilevel_presolve_lower_level=off`) | **POSITIVE, and one of the largest single wins on record:** `c1d-dombound-300` 341 solved vs `stallcap-300` 332 (+10 / −1), geo 0.56 v 0.65. The lb side added +1 (lotsize) in `lb-shift-300` (343) | LL presolve rule **C1.d**: a follower bound -- **either side** -- that a SINGLETON lower-level row already implies over the whole leader box needs no complementarity pair. The bound stays in the primal; its multiplier column is pinned to 0 so `add_complementarity_pairs`' `ub <= 1e-8` guard skips the pair. LL inequality rows are `<=`-normalized, so ONE row shape covers both: with `a*y_j + C_r x <= rhs` and `t_hi` the largest `rhs - C_r x` over the leader box, `a > 0` gives the weakest implied ub `t_hi/a` (dominated when `t_hi/a <= ub_j`) and `a < 0` gives the weakest implied lb, at the **same** extreme `t_hi` (dominated when `t_hi/a >= lb_j`) -- the flip in the division and the flip in which extreme is the worst case cancel. Soundness is a DUAL SHIFT, not "never active": whenever the bound is active the witness row `r` is tight, and `lambda_r' = lambda_r + mu_ub_j/a` (ub side) or `lambda_r' = lambda_r - mu_lb_j/a` (lb side), multiplier `:= 0`, is an equally optimal dual -- magnitude `mu/|a|` on both sides, and the sign of `a` is what keeps `lambda' >= 0`. So the model keeps ONE representative and discards the others (greedy replays the same dual shift on its own duals and PADM adopts the model's dual column bounds, which aligns both heuristics with it; both cover both sides). A witness row is a singleton in `y`, so it serves at most one variable and, by the sign of `a`, one SIDE of it; the two shifts can never compete for the same `lambda`. Committed LAST of the mutations that can pin a witness lambda to 0, in `apply_dominated`; a witness whose lambda has since been pinned to 0 can absorb nothing and is skipped. The lb side additionally refuses any pin whose witness ub is only representative-valid, because the ub side's `absorption_certified` needs the OPPOSITE sign there and is not a mirror (structurally unreachable today: the closed form declines every `a < 0` row). Reported on the `Dominated bnds` line of the lower-level presolve block as `N (lb X, ub Y)` (full rule: `ll_presolve.h`, `dominated_bounds` / `apply_dominated`) |
| `bilevel_ll_empty_d_rows` | bool | on | – | `HBS_LL_EMPTY_D` | default path (sub-gate of `bilevel_presolve_lower_level`) | new in this commit, so never set in any of the 157 recorded runs; ctest exercises BOTH shapes (`beers_unit_ll_presolve_emptyd` asserts the `[0, 0]` commit on an inequality and an equality row, `beers_synth_emptyd` + its `_llpoff` arm assert the optimum is unchanged) | **no aggregate measurement yet** -- a curated-set sweep is a separate step. What IS established: the rule is purely structural (no FBBT, no tolerance, no LP), and on the smoke set it fires in the tens of thousands of links (`neos-5114902-kasavu_0_100` 124124, `supportcase12_0_100` 84968). Node counts are EXPECTED to move; objectives are not | LL presolve rule **C1.e**: a lower-level row whose follower block is EMPTY (`D_p == 0`, i.e. the row reads `C_p x <=/= b_p` and constrains the leader only) has a provably removable multiplier, committed as `lambda_p := [0, 0]` in `apply_dual_side`. Three facts, none of them a tolerance: (i) `lambda_p` occurs in NO stationarity row, since its coefficient in column `j` is `-D_pj == 0`; (ii) its contribution to the strong-duality row is identically zero -- the base form carries `-b_p*lambda_p` and the SD link carries `z_p = lambda_p*(C_p x)`, together `-lambda_p*s_p`, which complementarity forces to 0 (inequality) or which vanishes identically (equality, `s_p == 0`); (iii) the follower dual objective term is `lambda_p*s_p >= 0`, so zeroing it weakly improves the minimised dual while preserving dual feasibility. Follower optimality is certified by the EXISTENCE of a valid multiplier vector, so no bilevel-feasible `(x, y)` is discarded. **BOTH bounds** are committed, not just the ub: an LL equality row's dual column is FREE, and a ub-only pin would leave `[-inf, 0]`, asserting `lambda_p <= 0`. The ROW ITSELF STAYS ENFORCED -- it constrains `x`, and re-tagging it as a leader row would shift `ul_num_primal_constraints` and every index keyed off the UL/LL split. Lands with the dead rows, i.e. BEFORE C1.d, because it is a pin SOURCE (a witness lambda pinned to 0 can absorb no mu); it can never collide with a C1.d witness anyway, since a witness is a singleton in the follower columns and an empty-D row is not. Side effect: the link's lambda box is the single point [0, 0], so the SD template folds it away (a zero term) at install and at the root instead of estimating it -- it can no longer veto coverage (the build-time gate `first_uncovered_sd_link` it used to unblock is deleted). Reported on the `Empty-D rows` line of the lower-level presolve block (`ll_presolve.h`, commit in `apply_dual_side`) |
| `bilevel_derived_dual_bounds` | bool | on | – | `HBS_LAMBDA_DERIVED` | default path | 2 runs, both `=0` (`full-lambda-off`, `qs-lambda-off`) | the closed-form derivation is load-bearing but the `=0` arm has no recorded aggregate; the related **`closedform-guard-300`** run measured the soundness guard as flat (342 = 342, 0 disagreements) while declining 63% of derived λ bounds on 9 instances | `derive_and_apply_lambda_bounds` (closed-form λ upper bounds), except where the SD-exact gates make it mandatory (`KktReformulation::sd_exact_gates_pass`) |
| `bilevel_strategy_value_cuts` | bool | on | off | `HBS_STRATEGY_CUTS` | default path; fires only where the gated-network fingerprint matches (tree-* family) | new 2026-10-05; not in `runs.db` | no off-arm measurement; the family is the only technique measured to move the tree-* root bound off 0 (0 -> 17.9-19.8) | Strategy-value root cuts (`strategy_cuts.h`, `KktReformulation::add_strategy_value_root_cuts`): value-function minorants separated by exact tree DP, Kelley closure capped at `min(30, max(5, 0.1*TL))` s. The off-switch exists for literature-only comparison arms; detection is a verified no-op on non-matching families |
| `bilevel_sd_exact_row` | bool | on | off | `HBS_SD_EXACT` | default path, plus a structural certificate that must match | never set in any of the 157 recorded runs; ctest covers both arms (`bilevel_sd_exact_row=off` and `=1`) | **POSITIVE where it fires:** on inter-fire, `tree-80_2-2-2_001` 455420 nodes / TL → Optimal in 2.8 s at 3 nodes; two further tree instances likewise; `rndgraph-50_1-3-3_002` TL → 21.3 s | Adds the exact strong-duality row directly to the KKT model (`KktReformulation::add_exact_sd_row()`, fed by an `SdRowSpec` built from the gated-network fingerprint), gated on `leader_binarization_certified()` (a purely STRUCTURAL certificate that the leader polytope projected to the linking vars is integral — box plus a laminar family of unit-cardinality rows: the gated-network fingerprint matches, every linking var is a cap-row partner with an exact `[0,1]` box, every UL row touching a linking var is a unit-coefficient uniform-sign row over linking vars only with integral rhs and laminar (pairwise nested-or-disjoint) supports — so nested integer budgets like `sum y <= 1` plus `sum y <= 2` certify, a totally-unimodular class — and the full-support budget row's `Phi` is integral with `Phi <= n` — declared variable types in `data_` are never consulted, since `-r lp-lp` relaxes only `model_` and structure is the only sound way to certify implied-binary linking vars; each leg has a wrong-answer counterexample in `beers/check/TestSdCertRefusal.cpp`) plus `data_.zero_sum_interdiction_certificate().ok` plus a certified `DualBoundProvider` — the closed-form reachability bound `M_v = W(R(v))`, free once the fingerprint matches. When it fires: one `u_r >= 0` column and one McCormick row per linked row (reusing the *already-existing* dual/leader columns — no duplicates), plus one linking row tying the primal follower witness to the dual side. Unlike the deleted lazy-SD cut path (removed 2026-09 with the whole lazy separator) this is a persistent row — and when it fires it also (a) unconditionally binarizes the linking vars (only — `binarize_linking_vars()`) and (b) makes `add_complementarity_pairs()` a no-op, so `compl_pairs_`/`compl_row_pairs_` stay empty — dropping complementarity registration entirely, not just deprioritizing it, unlocks HiGHS's generic MIP cut separators and most primal heuristics (both are gated off by `complementarityPresent()` whenever pairs are registered, even unused). These actions are atomic: dropping complementarity is only sound together with a binary leader, so `bilevel_sd_exact_row` cannot be decomposed into independently-toggleable flags. (Historical: while the lazy SD path existed (deleted 2026-09), firing also disabled its setup — the persistent row supersedes it, and running both together was measured to produce a wrong, too-high "proven optimal" bound.) **Measured on inter-fire** (300s limit, 1 thread): on the three tree instances it turns a timeout into a proven optimum — `tree-80_2-2-2_001` 455420 nodes / bound 44.27 / timeout becomes Optimal 56 in 2.8s at 3 nodes; `tree-80_3-3-3_004` similarly 3.3s at 17 nodes; `tree-50_1-3-3_004` 2.0s at 25 nodes. Random-graph instances are harder but still improve: `rndgraph-50_1-3-3_002` solves in 21.3s where baseline times out, while `rndgraph-80_1-3-3_001` and `rndgraph-80_3-3-3_001` both still time out with the dual bound lifted from 0 to 3.18 and 0.55 to 5. The split tracks `M_v = |R(v)|`: on an acyclic component the reachable set is small, on a cyclic one it approaches the whole component and weakens the McCormick envelope proportionally |
| `bilevel_sd_capacity_bounds` | bool | on | – | `HBS_SD_CAPBOUND_LAZY` | default path (needs the exact-SD certificate) | never set in any of the 157 recorded runs | **POSITIVE on its family:** 24/24 of the `rndgraph-50/80` stems proven optimal with presolve on, vs 23/24 with it off and a baseline that timed out on 21 | Lazy capacity-bound tightening of the exact-SD McCormick rows (`HighsSdCapBoundCuts`). The reachability bound `M_v = W(R(v))` is the whole connected component on these (symmetric) graphs, large enough that the block is INERT: concealing one unit of `h_v` costs the leader `1/M_v` of budget, so the block is vacuous iff `sum_v 1/M_v <= Phi` (measured 2.000 vs Phi=3 on `rndgraph-80_3-3-3_001`). The follower dual's flow structure gives the sharper `h_v <= w_v + phi(y)*max(outdeg(v)/Lambda, 1)`; substituting an incumbent Z makes it OPTIMALITY-valid (holds wherever `phi(y) <= Z`, hence at every optimum). Applied lazily because no incumbent exists at build time: the separator re-derives `M'(Z)` whenever `mipdata.upper_bound` improves — the incumbent the existing heuristic stack already produces — and emits a strictly stronger row, never mutating the installed one. Links are remapped through presolve (`HighsMipSolverData::remapCapBoundLinks`), so presolve and restarts stay ON. Declines when the leader objective carries its own `cu` terms (the MIP objective is then not a pure multiple of `phi`). **Measured** on the 24 `rndgraph-50/80` stems (60s, `-j 1`): 24/24 proven optimal with presolve on, vs 23/24 with it off and a baseline that timed out on 21 |
| `bilevel_follower_unboundedness_check` | bool | on | – | `--check-follower-unboundedness`, `--no-check-follower-unboundedness` | default path (independent of the lower-level presolve since 2026-11-19) | ctest `beers_follower_unboundedness_cli`, `beers_unit_follower_unboundedness` | -- | Theorem 4.6 recession rule within lower-level presolve, after upper-level presolve and before follower reductions and KKT construction. The `--no-` flag disables it; when both flags are given, the last one wins. The C++ solver API defaults to on; `Options::check_follower_unboundedness(false)` disables it. Uses original follower rows/bounds only. Bypasses fully boxed followers and exactly zero direction-box objective. A certified improving direction reports Infeasible (exit 2); otherwise follower presolve continues. Included in the lower-level report/timing. Until 2026-11-19 it ran only with the lower-level presolve on (`bilevel_presolve_lower_level=off` also removed it); it uses none of the presolve's structures and now runs on its own option alone, with the report row `Reductions off (bilevel_presolve_lower_level)` when the reductions are off. See [follower_unboundedness.md](follower_unboundedness.md) |
| `bilevel_greedy` | bool | on | off | `HBS_GREEDY` | default path | 6 runs, all `=0` (the `ctg-paper-*` all-heuristics-off baselines) | **POSITIVE:** the greedy rework is `heur-split-300` — 332 vs 329 solved (+3, 0 lost: atlanta-ip, sing326, sing44), geo 0.68 v 0.72, sgm(10) 2.98 v 3.46, net −1593.5 s | The greedy follower-completion heuristic (`bilevel_greedy.h`) |
| `bilevel_rounding` | bool | on | off | `HBS_ROUND` | default path; needs `bilevel_root_heuristics` and `bilevel_greedy` | 6 runs, all `=0` (the `ctg-paper-*` baselines) | no isolated A/B | The LP-point rounding heuristic (`bilevel_rounding.h`): side-fix and polish of each greedy root candidate. It polishes nothing else, so with greedy off (or all root heuristics off) it has no effect |
| `bilevel_padm_node` | bool | on | – | `HBS_PADM_NODE` | default path | 6 runs, all `=0` (the `ctg-paper-*` all-heuristics-off baselines) | **POSITIVE:** 2026-07-04 full-set sweep — xuLarge 33/59 (off) → 57/59 (root PADM) → 58/59 (node PADM); sgm-time 86s → 55s → 52s | Node-level PADM: re-run on the persistent instance from the LP point the fork publishes every 50th evaluated open node (`BEERS_TEST_PADM_NODE_FREQ` changes the 50 for tests). Budgets: cumulative pool of 5% of the B&B time limit, 20-iteration cap per run, exponential backoff (x2, max 64) after two consecutive non-improving runs. The objective cut is pinned to the incumbent so every accepted point improves. Full-set sweep 2026-07-04 (`scripts/results/padm_sweep/`, 6 configs x 95 mixed-integer instances, TL 180): defaults confirmed -- xuLarge solved 33/59 (off) -> 57/59 (root PADM) -> 58/59 (node PADM), sgm-time 86s -> 55s -> 52s; depth gate and node-pattern within noise, each losing 2 TL-edge solves; node PADM with root improvement rounds OFF (root mode first/stationary) drops to 55/59 despite ~60% more node-run improvements -- node runs cannot act before their first cadence point, so the early tree pays for the weaker root cutoff (1.45% vs 0.69% mean gap) Independent of `bilevel_padm_root` since 2026-11-19 |
| `bilevel_padm_lanes` | bool | on | off | `HBS_PADM_LANES` | root portfolio pass, `-j >= 2`; root PADM on; the test hook `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the two lanes one after the other at any `-j` | new 2026-09-29; not in `runs.db` | **POSITIVE on the check set, not yet on the 434.** The twin experiment behind it (`5ef1d36a6`, `-t 60 -j 1`, the 81 root-miss instances): the greedy seed is neutral for PADM's basin (a cold same-seed twin ties the seeded run on 21 of 23 and never wins), while the duals-first and scale-aware twins add 4 root optima (2AP05-15, xuLarge1000-3, xuLarge500-1, xuLarge600-7) and lose none; no twin ever produced a point where the seeded run found none. OBSERVED with the lanes on the 18-instance check set (`-t 60`): the chain's own rows identical with and without lanes on all 18, the node-0 incumbent never worse, better on 3 at `-j 2` and 6 at `-j 4`; lane runs 0.002-4.2 s each; 3 twin-winner instances re-run at `-j 4` under 4 CPU hogs give identical lane objectives and root incumbents; OR30x250-0.25_9.dat-0 (both lanes wall-cut and dropped) gives identical rows idle and under 4 CPU hogs | Root PADM twin LANES beside the serial chain: cold PADM runs on their own instances from the root LP point (no greedy warm start, no objective cut) -- `padm-dual-first`, table "PADM (dual seed)" (seeds the root duals, the alternation opens on the primal block, low opening penalty) at `-j >= 2`, plus `padm-scale-aware`, table "PADM (penalty)" (primal seed, scale-aware opening penalty) at `-j >= 3`. Launched at pass entry, joined before DVS, appended to the candidates after the chain's in that fixed order (ties go to the chain, then to the first lane); inject_best keeps the best objective. Budget: the pass-entry soft pool in ticks, never charged to the pool. **A lane's result is a function of its tick budget only; the wall cap is a safety net at 2x the budget and a lane it cuts contributes nothing.** MIP 1st blocks (certified integer leader columns) count no ticks; such a lane is bounded by the wall safety net only; if it completes on its own its point is kept (deterministic), if the net cuts it the point is dropped. Every LP block solve of a lane is tick-clamped to the run's remaining budget (`Options::clamp_every_solve`, lanes only), and the stall rescue gets what the first attempt left of that one budget (at least 1 effort-second, never gated on wall); the wall cap (`kLaneWallFactor` = 2 x the budget, from lane start incl. build and stall rescue, within the -t wall) fires only when the tick calibration mis-rates the lane's work by more than 2x (OR30x250-0.25_9.dat-0: one 1st-block LP 1.3e9 ticks in 30 s, ~5x; before any cap its lanes ran 299.9 / 56.6 s of a -t 300). A lane cut by a wall limit -- the net or the -t deadline -- keeps its row without objective and its candidate is dropped, like the at-bound stop; a sub-solve's non-time stop (iteration limit, cutoff, out of memory: limit `other`) keeps its point. The MIP thread waits at the join, so a lane that runs to its cap adds up to 2 pools to the root (OR30x250 at -t 120: root 0.79 -> 12.85 s). Each lane's HiGHS models run on 1 thread. DVS: the seeded walk runs first from the chain's own best candidate, exactly as without lanes; then, when the best lane point is strictly better than that source, once more from the lane point (row `dvs-lane`, "DVS (lane)"), both competing in inject_best (2AP05-2: the dual-seed lane's -29.5 is a dead DVS seed, padm-root's -25.75 walks to the optimum -47.375; 2AP05-15: the lane's -46.4 walks to -49.6). Stopped at the next simplex iteration once the chain attains the root bound; a stopped lane keeps its row but its candidate is dropped (its point depends on timing). GUARANTEED: the lanes never write chain state; the serial chain's engines, order and budget rules are unchanged. NOT guaranteed: the chain's outcome, which lanes can move through padm-root's cap (the completion's wall draw on the pool slows under lane contention -- accepted, like machine load at `-j 1`), `chain_stop` (same wall draws), and CLNS, which starts from the best incumbent (DVS (seeded) always starts from the chain's own source). `2` runs the same two lanes with the same budgets one after the other after the alternate pass, at any `-j`. Skip reasons print under `-V` (`[padm-lanes] skipped: ...`), as does one line per lane at the join. Design record: `heuristics.md`, "PADM twin lanes (2026-09-29)" |
| `bilevel_root_heuristics` | bool | on | – | `--no-builtin-root-heur` | default path | ctest `beers_user_heur_*_nobuiltin_highs_bnb` | -- | **Added 2026-10 (issue #3).** `Options::builtin_root_heuristics(false)`: switches off every built-in bilevel ROOT heuristic -- the root pass engines (completion + polish, DVS root-LP, PADM root, alternate-seed pass, PADM lanes, DVS seeded), the separation-round completion lane, the end-of-root re-run, DVS no-point, and the MIP side's complementarity RINS and root λ-overlay (the MIP side reads the same option). No engine instance is built. Untouched: upstream HiGHS heuristics, node PADM (builds its instance at its first node run) and node rounding, user heuristics (`Solver::add_heuristic`, see `heuristics.md`). The env knobs still apply on top (AND). Banner row `Root heuristics  built-in off (user + HiGHS only)`, printed only when off. ctest `beers_user_heur_*_nobuiltin_highs_bnb` checks the reference optima with it **The record:** **Added 2026-10 (issue #3).** `false` skips the MIP-side bilevel ROOT heuristics: complementarity RINS (`runComplementarityLnsLadder`) and the root λ-overlay (`rootLambdaOverlayAtHook`); ANDed with `bilevel_clns` / `bilevel_root_dual_overlay`. Set to `false` on the KKT model by `Solver` under `--no-builtin-root-heur`; the driver never writes the `true` value, so a `--highs-option` still wins. The gap-zero λ-overlay in the tree (`HighsSearch`) is not a root heuristic and is unaffected  |
| `bilevel_padm_root` | bool | on | – | `-P`, `HBS_PADM` | default path | `-P off` / `first` / `stationary` never benchmarked | -- | PADM at the root; `-P` chooses its stopping mode. Off also stops the PADM lanes (they are PADM runs). Node PADM is independent of it since 2026-11-19: with the root run off, node PADM builds its persistent instance at its first node run. `-P off` sets both this option and `bilevel_padm_node` off, a `-P` mode sets both on |
| `bilevel_dvs_seeded` | bool | on | off | `HBS_DVS` | root portfolio pass, last engine before `inject_best` | see the root primal stack section | -- | Seeded dual-vertex search from the best integral root candidate (`dual_vertex_search.{h,cpp}`, `KktHeuristics::dvs_root`); skipped when its source is the lane's own point and the lane walked out its neighbourhood, never on the SD-exact path or with integer columns |
| `bilevel_dvs_root_lp` | bool | on | off | `HBS_DVS_ROOTLP` | root portfolio pass, primary seed only | see the root primal stack section | -- | (The lane had a switch of its own at first; the root-LP switch had earlier belonged to the measurement arm this lane superseded, and was reused for the lane because it is the same idea.)  Root-LP DVS as an independent lane ahead of PADM where the completion does not open the chain (coupling > 0.10 or greedy-first off); its point competes in `inject_best` and, in hand, shrinks PADM's no-point cap.  Skipped when the root LP took more than 4x the lane cap in effort seconds |
| `bilevel_dvs_no_point` | bool | on | off | `HBS_DVS_NOPOINT` | end of root (kRootDone), no point after both portfolio passes | see the root primal stack section | -- | Root-LP DVS once per solve in feasibility mode with start presolve + dual-start IPM |
| `bilevel_dual_cleanup` | bool | on | off | `HBS_LAMBDA_CLEANUP` | default path | 4 runs, all `=1` — the flip certification (`lambdacleanup-on-300` vs `-off-300`), where `=1` was not yet the default | default-ON feature; the off arm exists as a recorded baseline | Canonical dual values for complementarity pair branching. The KKT node LPs are structurally degenerate in the dual block (zero-cost λ columns pinned only by stationarity rows), so the λ values at an LP vertex are pivot-order luck and value-based pair scores inherit that arbitrariness. At every pair-branching node with ≥1 raw-violated pair, a small persistent auxiliary LP (per-search instance, warm basis; float set = the pair dual columns closed over the dual-touching model rows, everything else fixed at the node solution; local-domain bounds; NO cuts) minimizes `Σ w_i·λ_i` with uniform weights (1 per pair with a violated partner, `BEERS_LAMBDA_CLEANUP_NONCAND_W` on pairs whose raw dual is already zero; uniform beat the true gap `w_i = \|partner value\|` over 434 instances at `-t 300` under both ranks, veto geomean 0.976 / product 0.984, [lambda_cleanup.md](lambda_cleanup.md)). Between calls only the changed bounds, costs and row sides go to the persistent LP, through the LP interface's set-form edits on every backend; each solve is still the backend's full solve with its final status checks. Cleaned duals re-rank the UNCHANGED raw candidate set under branching rule 0 only (the LP itself runs at every pair-branching node regardless of rule, feeding the prune and incumbent paths; all-zero cleaned duals fall back to the raw ranking); a gap-zero optimum with integral, primal-feasible node LP triggers an incumbent attempt with the cleaned overlay (independently re-certified by `addIncumbent`), and the node is pruned only once the certified cutoff has moved to the node's proven LP bound (dual-feasible LP and `objective ≥ upper limit`). Cleaned values are never written into the LP solution, pseudocosts, or domains; branching points stay raw. Structure guard: refuses (stays inert, counted) if the row closure escapes the dual block beyond `max(2·#duals, #cols/2)` columns. When the closure carries no fixed (node-valued) entries the system is the exact dual-completion system of the subtree, and a cold-solve-proven infeasible cleanup LP prunes the node as bound-exceeding; with mixed rows present (the default `-R` lin_sd row), an infeasible full system triggers a second cold probe with the mixed rows freed — infeasibility of the pure-dual subset alone is inherited by every subtree completion, so the prune survives the static SD block — the local dual bounds include cutoff-conditional tightenings, so the claim is "nothing better than the cutoff below here", never plain infeasibility (typical source: dual-bound tightenings the node LP never saw; FBBT cannot refute the row system). Cleanup rows are relaxed by feastol both sides (the node point satisfies them only to tolerance); a failed warm solve is retried once from a cold basis before falling back, except a warm solve stopped by its iteration or time limit, which falls back at once and is a futile call: after k consecutive futile calls (k <= 10) the next 2^k - 1 calls skip the LP (unclamped tree workers only; an Optimal solve resets the streak, a restart resets streak and skips). One `[lambda-cleanup]` stats line at end of solve, gated on `BEERS_LAMBDA_CLEANUP_STATS` (calls, LP iters, time, cold retries, fallbacks incl. infeas/iterlim/timelim breakdown, backoff skips, refused, infeasibility prunes, gap-zero nodes, incumbent attempts/accepted, picks changed, pairs zeroed/violated, and the user-solution dual repair block: attempts, within-tolerance, accepted, over-tolerance, LP failures, max residual) **Since 2026-11-19 the clean-up structure is built whenever the clean-up, the root lambda overlay (`bilevel_root_dual_overlay`) or the user-solution dual repair (`bilevel_user_solution_dual_repair`) is on**; this option then gates only the clean-up at branching (and its stats line). Before, it gated the build, so off also removed the overlay and the repair |
| `bilevel_clns` | bool | on | off | `HBS_CLNS` | top of `runRootHeuristicsPass`, root only, before the first node, not in sub-MIPs | see the root primal stack section | -- | Complementarity RINS (`HighsPrimalHeuristics::complementarityLns`, `beers/mip/HighsRootPrimal.cpp`): pin the pairs both the incumbent and the root LP decide on the same single side, search the restricted pair tree with `HighsSearch` in heuristic mode; a rung stops after 100 nodes without an improving publish |
| `bilevel_root_dual_overlay` | bool | on | off | `HBS_ROOT_OVERLAY` | first-root-LP call point (only after a root LP of >= 4 effort s; 20 before 2026-11-24, see `heuristics.md`) and end-of-root call point (only without an incumbent), not in sub-MIPs | see the root primal stack section | -- | Lambda overlay (`HighsLambdaCleanup::run`, global domain) on the root LP point before the root heuristics, published via `addIncumbent`; its cleanup LP is tick-clamped at 0.02 x the root LP's ticks (floor 2e6), its certification repair at 5x that.  An incumbent at the root bound skips the whole bilevel root portfolio Needs the clean-up structure, which it builds itself since 2026-11-19 (before, it also needed `bilevel_dual_cleanup` on) |
| `bilevel_node_cut_globalization` | bool | on | – | `HIGHS_COMPL_GLOBALIZE` | `-C node`/`both` — every read is behind `!atRoot` | 5 runs (`glob-434`, `gaudit-*`), `=0` ×3 / `=1` ×2 | **NEGATIVE:** `glob-434` 2-arm isolation over 434 — g2 = 351 solved, g0 = 350, **geo(g0/g2) = 0.9761, i.e. globalization ON is 2.4% SLOWER**, harm concentrated (plusBCPIns 0.655, 2AP05 0.826). Mechanism identified as a self-amplifying node-cut cascade. Moot on today's default, which never enters the node pass | Shifted-apex globalization of node cuts: derive a globally valid variant of each node cut (same basis, apex moved to globally valid bounds) and add it to the global cut pool, only for node cuts the selection accepts (keeps pooling aligned with most-violated-pair targeting; this was the knob's value 2, the default). The value 1 (pool the variant of every built candidate) is deleted |
| `bilevel_bound_product_cuts` | bool | on | – | `HIGHS_COMPL_BPC` | `-C node`/`both` — **`emitBoundProductCuts` returns unconditionally at the root** (`HighsComplementarityCuts.cpp`), so this cannot change anything on today's default | 7 runs, all `=0` | **NEGATIVE at the root, which is why root BPC is now skipped outright:** `rootnobpc-300` — 349 = 349 solved, sgeo(1) 1.63 = 1.63, sgeo(10) 3.23 = 3.23, direct sgeo 0.9991 over 429. BPC was not idle: 115 of 434 logs carry a bound-product line, ~16k cuts, all without effect | **Root BPC is skipped unconditionally since 2026-09-09** (`emitBoundProductCuts` opens with `if (ctx.atRoot) return;`, `HighsComplementarityCuts.cpp`), so on the shipped default this knob cannot change anything; it is a real feature switch only under `-C node`/`both`. Bound-product cuts s/s̄ + λ/λ̄ ≤ 1 for violated pairs whose BOTH sides carry finite globally valid upper bounds (dynamic: redcost tightening flips λ bounds finite on incumbents; Slater provides them statically). Row pairs expand the residual through the row. Re-emitted per pair only on >1% bound improvement. Pooling follows the globalization regime decision (buffered while probing, dropped when disabled — the ungated variant re-created the general* churn with 2 fresh TLs); with `bilevel_node_cut_globalization=off` pools directly |
| `bilevel_sd_root_block` | bool | on | – | `HBS_SD_AGGREGATE_ROWS` | default path | never set in any of the 157 recorded runs | **POSITIVE — this is the shipped SD design:** `sdagg-root4-300` 347 solved (first config beating mode 1's 346 on solved AND every metric, geo 0.53/0.55); `sdagg-root6-300` re-certified it at bare defaults with zero flips | `addSdRootAggregateModelRows` (`HighsSdRootAggregate.cpp`) |
| `bilevel_sd_root_corners` | bool | on | – | `HBS_SD_AGGREGATE_CORNERS` | default path | never set in any of the 157 recorded runs | **POSITIVE:** on the 270 where the block builds, `complcorner-r270` (dual row + all four corner families) gives 244 solved vs 241 and geo 0.913; `aggdrop-r270` (dual row only, no corners) gives 244 / 1.005 | Regime corner rows in the SD root block (`HighsSdRootAggregate.cpp`) |
| `bilevel_sd_root_ef` | bool | on | off | `HBS_SD_AGGREGATE_EF` | default path, SD root block built and not a one-facet closed-form projection | new 2026-10-05; not in `runs.db` | no measurement yet; added for the literature-only comparison arm | `0` delivers the regime CORNER rows only: neither the plain probe LP nor the extended formulation is solved, so there is no aggregated (dual-optimal α) row, no vacuity verdict, no vacuous-probe root-basis seed and no plain-optimum heuristic seed. The root block row reads `EF off (bilevel_sd_root_ef=off), corners only` |
| `bilevel_plain_optimum_seed` | bool | on | – | `HBS_SD_DUAL_SEED` | SD root block on and its EF row on (the seed is the plain probe LP the EF's vacuity gate solves) | 434 runs since 2026-11 at the default; the off arm was `bilevel_plain_optimum_seed=off` | **POSITIVE:** 348 vs 347 solved together with the one-facet shortcut (heuristics.md) | The plain root LP optimum, solved for the SD root block's vacuity gate, is stored as a second root seed; greedy and PADM re-run from it and the better objective is kept. No extra LP: with `bilevel_sd_root_ef=off` there is no seed |
| `bilevel_user_solution_dual_repair` | bool | on | off | `HBS_USERSOL_DUAL_REPAIR` | a heuristic point fails certification only in its dual block; the dual clean-up structure exists (built whenever the clean-up, the root overlay or this repair is on) | default since 2026-10; the off arm was `bilevel_user_solution_dual_repair=off` | -- | The duals of a rejected user solution are re-derived at its fixed primal part (`HighsLambdaCleanup::repairAtFixedPrimal`) and the point is certified again; off reports the rejection as `disabled`. Until 2026-11-19 the structure was built only with `bilevel_dual_cleanup` on, so the clean-up's off switch also removed this repair; the literature preset therefore sets it off |
| `bilevel_leverage_branching` | bool | on | – | `HBS_BRANCH_LEVERAGE_MAX` | default path; needs `bilevel_root_probing` | certified in `leverage03-300` (434 curated) | **POSITIVE:** 352 = 352 solved, 0 objective disagreements; six instances move, net -50.3 s (neos-2978193-inde_50_50 -19.7 s, mushroom-best both splits -15.4 s each) against +0.21 s of residual churn | **Leverage-promoted branching candidates.** `HighsSearch::complementarityBranch` only offers pairs the node LP VIOLATES, but on a KKT model the highest-value dichotomy is routinely one the LP satisfies (its dual sits at 0 there) while its dual-zero child unlocks a mass FBBT cascade. `complementarityRootProbe` already evaluates both sides of every pair, so it publishes those whose two-sided value `min(zA, zB)` reaches `rootLP + _FRAC * root_gap`, best first, capped at 8 (`kLeverageMax`); the search branches on the first still open in a node. `bilevel_leverage_branching=off` disables it. PRIORITY only -- both children must still strictly tighten the domain, and the promotion only reorders a decision the ordinary loop already made. **`_FRAC` is 0.3, not 0.1**: at 0.1 the first sweep showed one real regression (`lseu-0.900000` 19875 -> 40864 nodes, +3.88 s) from a single marginally-qualifying pair. The separation is wide -- the harmful pair drops out between 0.1 and 0.2 while both useful pairs survive to 0.5 -- and raising the gate also cut incidental churn from 30 moved instances to 6. Ranking by the ONE-SIDED degradation was measured and does NOT work (mushroom stayed at 2233 nodes). Mechanism and safety argument: `compl_probe.md`. At most 8 pairs are promoted (`kLeverageMax`, a constant, the former default of `HBS_BRANCH_LEVERAGE_MAX`); the gate fraction `_FRAC` is the environment variable `BEERS_BRANCH_LEVERAGE_FRAC` (its own row). |
| `bilevel_root_probing` | bool | on | off | `HIGHS_COMPL_PROBE` | default path | 8 runs — `=0` ×6 (paper baselines), `=7` ×1, `=3` ×1 (`probe-lp-ab`) | **POSITIVE:** 2026-07-05 re-sweep on 69 interdiction instances — probe7 fastest (sgm 4.16 s, nodes 1242 → 548 vs probe0) | Probing on complementarity pairs against the cutoff, on a private domain copy under temporarily applied unfiltered reduced-cost caps: force one side, propagate, optionally re-solve a private LP copy (seeded from the root LP with its cuts) with the cutoff as objective limit; a refuted side applies the opposite side globally. On = the former mask 7: column-pair and row-pin decisions, LP-backed. The mask values that selected subsets (bit 1 = column pairs, 2 = row pins, 4 = LP-backed; any older A/B that used bit 1 before 2026-09-17 measured something else) were parameterizations of the one feature and are deleted; off = the former `0`. With the probe off its reduced-cost fixing and leverage branching do not run either. Passes run only while the tree is empty: initial root processing (one per incumbent improvement found there) and post-restart. LP-backed probing gives CPLEX-parity root closure on interKP (1 node with optimal start; N+1 nodes otherwise). Default 7 confirmed by the 2026-07-03 sweeps over benchmark-interdiction at TL 60s (`scripts/results/probe_sweep/`, post-guard-fix run): 39/69 solved vs 37 off (newly closes K5030W12.KNP and interdiction55-9), ~11% faster on the commonly solved set, 6/10 discriminating bound races won (loses interdiction40-9, 45-8, K5030W07 to root-pin tree-steering). Re-sweep 2026-07-05 on top of the PADM defaults (`scripts/results/probe_padm_sweep/`): every mode solves 49/69 (up from 37-39 pre-PADM; the 20 remaining are the bound-tied-at-0 tree/rndgraph family, which probing cannot touch -- with the bound at 0 the cutoff refutes nothing), probe7 remains fastest |
| `bilevel_compl_propagation` | mask 0-7 | 5 | 0 | `HIGHS_COMPL_PROP` | default path | 6 runs, all `=0` (paper baselines) | mask 7 explicitly not recommended (churns on general20-20-10-20-20-4); default 5 otherwise unmeasured on the curated set | Pair propagation rules, each a separate propagator and so kept as the bits of a mask (any value 0-7): 1 = primal positive → dual 0, 2 = slack positive → dual 0, 4 = dual positive → pin row active; `0` = off. Pairwise masks (3, 5, 6) are sound with scale-aware margins; mask 7 not recommended (churns on general20-20-10-20-20-4) |
| `bilevel_reduced_cost_tightening` | mask 0-3 | 3 | 0 | `HIGHS_COMPL_REDCOST`, `HBS_PROBE_REDCOST` | default path | 6 runs, all `=0` (the `ctg-paper-*` all-off baselines) | default 3 never re-swept on the curated set; the `=0` arm exists only as part of the paper baseline bundle | Cutoff-driven reduced-cost bound tightening for pair members, a mask of its two parts: 1 = at the root (the root replay of global bounds on each new incumbent, and the root probe's reduced-cost fixing from its side optima), 2 = at the nodes (local domain). `0` = off; 3 = both (default). The environment variable `HIGHS_COMPL_REDCOST` that this option replaces did not cover the root probe's reduced-cost fixing, which ran whenever the probe was LP-backed; bit 1 of this option does, so `0` and `2` also switch the probe's fixing off. *Weak* inf→finite flips are always rejected (accepting them cost ~10ms/node dense propagation for no pruning) |
| `bilevel_pair_restarts` | bool | on | off | `HBS_PAIR_RESTART` | pure-pair model (no integer columns, complementarity pairs present -- every curated instance under `-r lp-lp` unless `bilevel_sd_exact_row` binarized the leader); serial tree only (the async tree, default at `-j >= 2`, skips it, its single-worker pre-phase included; enabling it there measured mixed on 2026-11-27, issue #82, [measured_negatives.md](measured_negatives.md)) | certified 2026-10-01: `pairrestart-m3g25-300` vs `pairrestart-m0-300` (434, `-j 1`) | **POSITIVE (small):** 352 = 352, 0 flips, 0 disagreements, sgeo(10) 2.42 vs 2.44; fires on 5 time-limit instances only, all 5 end with a better dual bound (l152lav 4739.5 -> 4779.1, widden_50_50 -1603.5 -> -1389.1, nw04, cmflsp, mod010) and 3 with a better primal; every other instance node-identical. A gap share of 0.10 (`pairrestart-m3g10-300`) fires on 13 and starts hurting solved instances (2AP05-8 x2.66, xuLarge1000-1 x1.54 nodes) | The one restart path for pure-pair models (the stock root/tree triggers stay off, see `restart_policy.md`): restart once the tree has improved the incumbent by 0.25 of the gap at tree start (incumbent and dual bound frozen when the tree starts; internal minimization sense, so both objective senses work), at most 2 times per solve, and not once half of the tree weight is pruned (constants). Presolve then re-runs under the new cutoff, and so does the cutoff-driven root probe when the rebuild changed the model (`compl_probe_rearm_`) and its 5 s budget allows. Logs `[pair-restart] incumbent trigger at node N: a -> b (x% of the tree-start gap to lb)` and, for every pair-model rebuild, `[pair-restart] #n ... cols a->b rows c->d nnz e->f pairs p->q row-pairs r->s` |
| `bilevel_root_lp_race` | bool | on | – | `HBS_ROOT_RACE` | pair model, main MIP, first basis-less root solve, `threads >= 2`, independently of the work/wall budget setting | the `-j 2` ctest `beers_general20-20-20-20-20-2_j2` (wall mode) | `root_lp_racing.md`: root LP 85 -> 55 s and similar at `-j 2` | Races the dual simplex on the first root LP against IPX and HiPO lanes started after a 1 s grace, on LPs up to 50e6 nonzeros (constants); mechanism and log in `root_lp_racing.md` |
| `bilevel_presolve_compl_redundancy` | bool | on | – | `HBS_COMPL_REDUNDANCY` | default path | 1 run (`c5-redundancy-300`, `=1`) — the flip certification, when `1` was not yet the default | **POSITIVE, and it set the default:** 329 vs 328 solved, geo 0.77 v 0.78 both shifts, 0 disagreements; sorrell3 63.5 → 2.6 s, n3seq24_0_100 newly solved; one regression (cvs16r128 0.5 → 2.0 s) | Gates the C5 vacuous-dual pair release (`HPresolve::complRedundancyRelease`); `=0` restores pre-C5 presolve |
| `bilevel_presolve_compl_prescan` | bool | on | – | `HBS_COMPL_PRESCAN` | default path, presolve of a model with complementarity pairs | not in `runs.db` | `ll_presolve_spec.md` C6: motivated by 4 instances decided infeasible in presolve; read-only, so exact on every feasible model | Rule C6: up-front complementarity infeasibility prescan (`HPresolve.cpp`, `complInfeasiblePrescan`); spec and proof in `ll_presolve_spec.md` |
| `bilevel_presolve_compl_dual_fixing` | bool | on | – | `HBS_COMPL_DUALFIX` | default path (HPresolve `dualFixing` on a model with complementarity pairs) | new 2026-10-07; not in `runs.db` | presolve-only on the 80 curated instances where the upper-level pure-leader dual fixing fires (285761 fixings): with that front-end rule OFF and this ON the presolved model is identical on 73 and smaller on 7 (lectsched x4 ~15% fewer rows/cols at equal pairs; co-100 x2 1-2 cols; neos-787933_50_50 2152 fewer cols but 277 more pairs); front-end rule on or off makes no difference once this is on; presolve time 78.3 vs 78.7 s | Exemption from the blanket dual-reduction ban under complementarity (`HPresolve::complDualFixExempt`): the plain lock-based fixing of `dualFixing` may fix a column that is no pair member and appears in no pair row. Moving it in its lock-free direction keeps every row feasible, changes no pair member and no pair row residual, and does not worsen the objective, so an optimum survives (optimality-based, class C). Only a fix at a FINITE bound is exempt: a lock-free direction with an infinite bound is left alone (fixing at +-inf reported neos-2746589-doon_0_100 "Primal infeasible or unbounded"; ctest `beers_synth_dualfix_inf`). Substitution, the single-equation extension and bound strengthening stay banned. Counted under `BEERS_PRESOLVE_TIMING` as `[compl-dualfix]` |
| `bilevel_presolve_compl_probing` | bool | on | off | `HBS_PRESOLVE_COMPL_PROBING` | default path, presolve of a model with complementarity pairs | 434 campaigns of 2026-11-24 (`-r lp-lp`, 300 s, one thread, one binary, only this option switched): `mainpcp-off-lplp-434`, `mainpcp-lit-lplp-434`, `mainpcp-litoff-lplp-434` against the default arm `mainovl-ref-lplp-434` | **POSITIVE:** default 351 solved with it against 347 without (off/on total time 1.042, B&B time 1.057; 0.990 / 0.995 on the 347 solved by both, 302 of them with identical trees); under the `literature` preset's other settings 325 against 321 (1.034 / 1.046; 0.986 / 0.997 on the 321 solved by both). Without it lotsize_0_100, lseu-0.900000, nexp-150-20-8-5_50_50, sp98ar_50_50 (default) and neos-2978193-inde_50_50, nexp-150-20-8-5_50_50, sp98ar_50_50, lseu-0.900000 (literature settings) end at the limit; its cost shows on large one-node models (n3seq24_0_100 12 to 28 s, ex9 about 20 s under the literature settings). No wrong result. The `literature` preset switches it off since 2026-11-24 (the probing is this solver's, not the literature's): literature runs before that date had it on and are not comparable (325 -> 321 solved on this set) | Complementarity probing INSIDE HPresolve (`HPresolve::complementarityProbing`, once per presolve run, late in the main loop): each pair side tentatively fixed to zero and propagated, bounds valid in both branches committed, an infeasible branch fixes the opposite side. Distinct from the root probe (`bilevel_root_probing`), which does not gate this pass |
| `bilevel_parallel_tree` | bool | on | – | `--serial-tree`, `--parallel-tree` | `-j >= 2`, with either tick or wall budgets | ctest `beers_general20-20-20-20-20-2_j2`, `beers_parallel_tree_rule` (which tree a `-j 2` run gets), `beers_async_tree_restart_stock` (a restart in the asynchronous tree) | -- | **Default at `-j >= 2` since 2026-09-23** (`--serial-tree` forces the serial tree). Parallel branch-and-bound TREE search on the `-j` threads: sets the HiGHS option `parallel=on`, which `HighsMipSolver::getMaxNumWorkers()` requires in addition to `threads >= 2`. Ignored at `-j 1`. Pair models run the asynchronous loop ([parallel_tree_search.md](parallel_tree_search.md)), plain MIPs upstream's barrier loop. **The interim rule is deleted (2026-11-27, issue #82):** from 2026-11-23 a model with complementarity pairs AND integer columns (in practice `-r mip-lp`) kept the serial tree at any `-j` unless the run named the parallel tree, because the asynchronous tree had no restarts; with them the asynchronous tree beat that serial tree on every measured instance where the two differ (40-instance `-r mip-lp` sweep at `-j 4`: 30 solved runs against 28; parallel_tree_search.md, "Deleted 2026-11-27").  The request plumbing went with it (`Highs::setBilevelParallelTreeRequest`, `HighsBilevelAnnotations::parallel_tree_requested`), and the Configuration row no longer distinguishes a named from a default parallel tree. The Configuration row states the setting (`parallel`, `parallel (barrier loop)`, `serial`, or the raw `parallel` that decided it), and the Branch-and-bound block names the tree that runs (`Tree search  parallel, asynchronous, N workers`, `parallel, barrier loop, N workers` or `serial`). **Tree only:** root, presolve and heuristics are the same in either tree mode. The async loop is not deterministic.  It restarts since 2026-11-27 (issue #82): the stock huge-tree vote is cast at worker 0's dive ends (one vote per 100 nodes of all workers) and confirmed at the next pause; a confirmed restart stops the parked workers and re-enters the root (`-V`: `[async-tree] ... restart`; parallel_tree_search.md, "Tree restarts in the asynchronous tree").  Pure-pair models never take the stock vote, so in the parallel tree they lose only the pure-pair incumbent restart (`bilevel_pair_restarts`, serial tree only). With more than one worker the node-heuristic hook does not run inside the dives: the workers defer their cadence points and the main thread replays them at the asynchronous loop's pauses and at the barrier loop's round tops (the newest 16 points per sync, fewer above 2^22 doubles; `-V` prints a `[node-hook]` line with the counts; parallel_tree_search.md, "The node-heuristic hook"). The C++ API now has the same default as the command line (it had `Options::parallel_tree(false)`): at `threads >= 2` the tree is parallel unless this option is off |
| `bilevel_node_relaxation` | string | default | – | – | tree nodes of pair models (not the root, not sub-MIPs, not models without complementarity pairs, which always use `default`) | ctest `beers_node_relaxation_seam_*` (a test-only registration) | -- | **Added 2026-11-19.** The node relaxation of the tree search ([node_relaxation.md](node_relaxation.md)): `default` is the joint LP (`DefaultNodeRelaxation`, `beers/node`), any other value a name registered with `beers::registerNodeRelaxation` before the solve. A name nobody registered warns once and uses `default`, and normal output reports a `Notice` (`not registered; uses default`); `-V` also annotates the `Features` expansion. The product registers no other implementation |
| `bilevel_compl_root_cuts` | bool | on | off | `-C` | pair models | `-C none` in 7 runs, `-C root` in 6 (157-run DB) | Complementarity cut placement: `none`, `root`, `node`, `both`. The `root` default (root separation on, node separation off) was certified with the first-LP heuristics and the bound-stall exit: 352>351 solved and faster on every aggregate vs the old `node` default (boundstall2-rootcap30-300 vs heurhook-300); node separation's one structural win (lotsize) is root content the root pass now delivers once. Root bound-product cuts are skipped unconditionally (measured causally inert, rootnobpc-300) | Complementarity intersection cuts at the root: they enter the global cut pool (efficacy selection, aging) and open the multi-round root separation loop. The root-lane flag the separator reads is `root || !node`: with both options off (`-C none`) separation is off but the flag stays set, so the root loop keeps its 25-round stall limit and the bound-stall exit, as `-C none` always had (`compl_root_cuts_lane`, `feature_controls.h`). A plain MIP (no pairs, not a driver model) keeps the stock 3-round limit whatever the options say. Replaces the HiGHS options `mip_complementarity_cuts` / `_root_cuts` (HiGHS-side defaults on / off, which the driver overwrote in `run_mip`); a pair-API user now gets the driver's defaults |
| `bilevel_compl_node_cuts` | bool | off | off | `-C` | pair models | `-C node` / `both`: 0 explicit runs | see `bilevel_compl_root_cuts` | Complementarity intersection cuts at the tree nodes, locally valid (their globalized variants: `bilevel_node_cut_globalization`). Replaces `mip_complementarity_node_cuts` (HiGHS-side default on, overwritten by the driver) |
| `bilevel_presolve_compl_tightening` | bool | on | – | -- | HiGHS presolve on, pair models | new 2026-11-19 | -- | The complementarity bound tightening inside HiGHS presolve (`HPresolve::complementarityBoundTighten`): the C2 scratch FBBT pass, the C3 finite member upper bounds, the pair-rule fixpoint, and the free-dual upper bounds (`complFreeDualUbPass`). Off skips them; the C5 redundancy release (`bilevel_presolve_compl_redundancy`) and the release of resolved pairs still run -- the release is bookkeeping that `shrinkProblem` needs, so it has no control. Before this option only `-p off` removed these rules, with all of presolve. ctest `beers_general20-20-10-20-20-4_compl_tightening_off_highs_bnb` keeps the reference optimum |
| `bilevel_parallel_root_probe` | bool | on | – | -- | `-j >= 2` in wall mode; LP-backed pass with >= 64 column pairs, not under `-b probe` | new 2026-11-19 | -- | The root probe's pass fanned out round-robin over all threads (private domains and LP copies, coupled through the decision bus); off runs the pass serially at any `-j`. ctest `beers_bmilplib_410_8_j2_parallel_probe_highs_bnb` (200 column pairs: the side worker's slice must appear in the `BEERS_PROBE_TRACE` output) and `..._off_highs_bnb` (no slice, the reference optimum); `beers_bmilplib_410_8_{lplp,miplp}_j4_probe_side_threads_highs_bnb` (no side-worker access to shared MIP state while the side workers' proofs and pre-sniff candidates run; issue #125, [compl_probe.md](compl_probe.md), "Side workers never touch shared MIP state") |
| `bilevel_cut_use_detector` | bool | on | – | -- | pair models with node separation rounds (`mip_allow_cut_separation_at_nodes`, on by default; the rounds run with node cuts off too, on the global pool's root cuts); it acts with node cuts on (`bilevel_compl_node_cuts`) or with more than one tree worker | new 2026-11-19 | -- | The cut-usefulness latch (`HighsSeparation::separationRound`): over a window of node separation rounds (`BEERS_CUTUSE_WINDOW`) it decides once whether the rounds lift the bound often enough (`BEERS_CUTUSE_MINFRAC`). "Yes" (phase 1) shortens the plunges of the parallel tree from 100 to 15 nodes when it has more than one worker; "no" (phase 2) stops the node cuts. Off never decides (phase 0): node cuts run to the end and the plunges keep their length of 100. The banner does not list it as having no effect: at one thread with node cuts off it has none, but the declared dependencies cannot say "node cuts or more than one thread". ctest `beers_general20-20-10-20-20-4_cut_use_detector_off_highs_bnb` (`-C both`) |

**Removed, no replacement.** These 82 variables stop the run (exit 1);
their value is fixed in the code or their code is deleted, and
`git log -S<name>` finds the commit that removed each, with the reason:
`HBS_CLNS_LADDER`, `HBS_CLNS_NODES`, `HBS_CLNS_TIME`,
`HBS_COMPL_PROBE_MAXFRUITLESS`, `HBS_COMPL_PROBE_PAIRSAFE`,
`HBS_COMPL_ROWDIRTY`, `HBS_CUT_ANCHOR_MINSHIFT`, `HBS_CUT_MINSCORE`,
`HBS_CUT_MINSCORE_DEPTH`, `HBS_CUT_MINSCORE_F0`, `HBS_CUT_MINSCORE_LOW`,
`HBS_CUT_ROOT_LIMIT`, `HBS_CUT_TILT_BESTOF`, `HBS_DVS_DRY`,
`HBS_DVS_EARLY_NOPOINT`, `HBS_DVS_MAX_NNZ`, `HBS_DVS_NOPOINT_TIME`,
`HBS_DVS_ROOTLP_DRY_MIN`, `HBS_DVS_SEEDED_DRY`, `HBS_EQ_DEFER`,
`HBS_FACE_CANON`, `HBS_FBBT_INFMARK`, `HBS_FC_HPR_SEED`,
`HBS_GREEDY_COUPLING_GATES_COMPLETION`, `HBS_GREEDY_COUPLING_MAX`,
`HBS_GREEDY_CUMULATIVE_CLOCK`, `HBS_GREEDY_DOMBOUND_SHIFT`,
`HBS_GREEDY_FOLL_PRESOLVE`, `HBS_HEUR_POOL_K`, `HBS_HEUR_SKIP_GAP`,
`HBS_HEUR_WALL_CLAMP`, `HBS_HEUR_WALL_STOP`, `HBS_LAMBDA_CLEANUP_RANK`,
`HBS_NODE_HEUR_POOL_FRAC`, `HBS_PADM_DUAL_BOUNDS`, `HBS_PADM_LANES_MAX_NNZ`,
`HBS_PADM_NOPOINT_CAP`, `HBS_PADM_PROBE_MAX`, `HBS_PADM_SEED`,
`HBS_PAIR_RESTART_GAPFRAC`, `HBS_PAIR_RESTART_MAX`,
`HBS_PAIR_RESTART_TREEWT`, `HBS_PARALLEL_START_NODES`,
`HBS_PARALLEL_START_SECS`, `HBS_PLUNGE`, `HBS_PROBE_CAPOUT`,
`HBS_PROBE_ITERLIMIT`, `HBS_PROBE_PROPSWEEP`, `HBS_PROBE_PROPSWEEP_WORK`,
`HBS_PROBE_TAIL_MIN`, `HBS_REPAIR_PERSIST`, `HBS_ROOT_PRIMAL`,
`HBS_ROOT_RACE_GRACE`, `HBS_ROOT_RACE_LANES`, `HBS_ROOT_RACE_MAX_NNZ`,
`HBS_ROUND_SECS`, `HBS_ROUND_TRIES`, `HBS_R_COMPL_OES`,
`HBS_SD_ONEFACET_MIN_NNZ`, `HBS_SD_ONEFACET_SHORTCUT`,
`HBS_SD_ROOT_AGG_ONLY_FAM`, `HBS_SD_VACUOUS_SEED`, `HBS_SEP_BOUND_STALL_K`,
`HBS_TREE_ASYNC`, `HBS_TREE_ASYNC_HEARTBEAT`, `HBS_TREE_ASYNC_MIN_OPEN`,
`HBS_TREE_WORKERS`, `HBS_USERSOL_REPAIR_ITERS`, `HIGHS_COMPL_CAND_MULT`,
`HIGHS_COMPL_DYN`, `HIGHS_COMPL_FBBT_BUDGET`,
`HIGHS_COMPL_GLOBALIZE_MAXDEAD`, `HIGHS_COMPL_GLOBALIZE_MINREL`,
`HIGHS_COMPL_PAR`, `HIGHS_COMPL_PROBE_MIN_FOLLOWUP`,
`HIGHS_COMPL_PROBE_STALL_FRAC`, `HIGHS_COMPL_PROBE_STALL_MAX`,
`HIGHS_COMPL_PROBE_STALL_MIN`, `HIGHS_COMPL_PROBE_TIME`,
`HIGHS_COMPL_PROP_DYN`, `HIGHS_COMPL_TILT`, `HIGHS_COMPL_TILT_L`.

Five names in the Replaces column, `HBS_UL_FBBT`, `HBS_PADM`,
`HBS_SD_DUAL_SEED`, `HBS_USERSOL_DUAL_REPAIR` and `HBS_PROBE_REDCOST`, were
not read even before the feature controls: the knob pruning of 2026-11-19
had already removed them, together with the 82 above (87 names in all).
They are refused with the name of the option that holds their feature now.
The error for `HBS_PADM` also names `-P` (its stopping mode), and the one
for `HBS_PADM_NODE` says that node PADM runs at every 50th evaluated open
node, and that another frequency is set through the C++ API
(`Options::padm_node_freq`).

<!-- rename-to-beers: off -->
**Old prefixes.** Until the rename to Beers (2026-11) the solver's
environment variables were `HBS_*`, the MIP layer's own ones
`HIGHS_COMPL_*` and `HIGHS_USERSOL_NODE_FREQ`, and PADM's two
`PADM_DUAL_RESOLVE` and `PADM_SOLVER_LOG`; they are `BEERS_*` now
(`HIGHS_COMPL_X` is `BEERS_COMPL_X`, `PADM_SOLVER_LOG` is
`BEERS_PADM_SOLVER_LOG`).  No other `PADM_*` name is read, and none is
refused.  The retired names in the table above
and in this list keep their old spelling, because that is the name an old
script sets.  Any variable with an old prefix stops the run (exit 1), with
one of three messages: a name in the table's replaces column, "no longer
read; use the solver option ..."; a name in this list, "was removed"; any
other, "no longer read: environment variables now use the prefix BEERS_;
X would be BEERS_Y" (`retired_environment_error`,
`renamed_environment_name` in `beers/core/feature_controls.cpp`).
<!-- rename-to-beers: on -->

## `BEERS_*` environment variables (solver wrapper, `beers/`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_NODE_PROFILE` | default path, `-j 1` (file-static accumulators) | never set in any of the 157 recorded runs | print-only, but its 2026-07-08 finding is load-bearing and recorded in Meaning (skipping entry FBBT: xuLarge600 269 vs 183 nodes) | set/unset (presence-test) | **Scope:** the instrument spans MIP-side sites only — driver-loop segments, in-eval bookkeeping, entry propagation, the node-LP solve and its `resolveLp` sub-splits — not just the FBBT-vs-node-LP split described below (the HEkk wrapper / solve / rebuild / iteration timers were removed with the fork's simplex tuning). Every gated site has a symmetric untimed arm, so no decision reads it. Per-node cost breakdown to stdout at cleanup: entry FBBT propagation vs node LP resolve (ms/node, prop/lp ratio), propagation yield (bound-changes/node, % of nodes it prunes pre-LP), and the complementarity-propagate share of that. Serial only. Measured finding (2026-07-08, do not re-propose trimming): on xuLarge the entry propagation is 2–16 ms/node (up to 69% of the LP) with ~0 direct pruning yield, but an A/B skipping it is neutral-to-harmful (xuLarge600 269 vs 183 nodes) — its value is LP-relaxation tightening, not pruning, and it pays for itself. The node LP solve dominates (14–24 ms/node on xuLarge, ~0.3 ms on small general) |
| `BEERS_WRITE_SOL` | default path | never set in any of the 157 recorded runs | print-only dump | file path | Dump the full KKT-space solution (17-digit precision) after the solve |
| `BEERS_WRITE_MODEL` | default path | never set in any of the 157 recorded runs | print-only dump | file path | Write the KKT model (MPS) before solving |
| `BEERS_PADM_DEBUG` | default path | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 — parsed by `beers_env_on`, so **`=0` does NOT enable** (this row said `set/unset` until 2026-09-10) | One line per node-origin user-solution query (published point size) and one `[padm-node-dbg] run=... incumbent=0|1 clamp=Fx clamp_hits=... budget_ticks=... ticks_used=... iters=... limit=... charged=... wall=...` line per node-PADM run (stdout: the incumbent gate, the block-solve clamp factor -- 1x with an incumbent, `kNodePadmSafetyClampFactor` 5x without, 0x in wall mode --, block solves the clamp interrupted, the work budget and what the run used, the limit that ended the run, the pool charge and the wall time); also one `[padm-root-dbg]` line after the serial root run (iterations, penalty updates, improvement rounds, exit status -- shows whether the penalty-1 attempt or the scale-aware fallback produced the point), and the same line per root PADM lane as `[padm-dual-first-dbg]` / `[padm-scale-aware-dbg]` (stderr; also the lanes' stall-rescue line, and one `mip_1st=0|1 budget=... wall_cap=...` line per lane before its run). After the root greedy completion, one `[greedy-budget] cap=...s pool_left=...s tick_limit=... ticks_used=... work=...s wall=...s found=0|1 foll=... hpr=... dual=...` line (stderr): the completion's wall cap, the heuristic pool left, its tick limit (0 in wall mode), the work it booked in ticks and in seconds at the policy rate, its wall time (print-only), whether it found a point, and per LP (follower, HPR, dual LP) solves / iterations / ticks / seconds / work stops. Before the PADM (alt) run, `[padm-alt-warm] installed=0|1` (stderr) says whether the main run's warm-state record was installed on both blocks ([heuristics](heuristics.md), "PADM (alt) warm start"). The `iters=...` line ends with `limit=ticks|wall|stop|other|none`, the limit that ended the run. Two dual-pin diagnostics ride the same gate: `[padm-dbg] adopted N of M KKT dual column bound(s) in the 2nd block (K of them LL-presolve zero pins)` (stderr, once per PADM instance built -- the root instances are built inside a `CoutSilencer`) and a `dual-bound check` line per injection attempt, counting the candidate's dual columns outside the KKT model's column bounds and splitting off how many of those are LL-presolve pins |
| `BEERS_C1D_ABSORB_STATS` | default path | never set in any of the 157 recorded runs | print-only audit of the C1.d dual shift | set/unset | Audit of the C1.d dual shift, off by default and deliberately OUTSIDE `apply_dominated`'s loop. Prints two `[c1d-absorb]` lines: how many committed pins sit on a witness lambda whose committed ub is only REPRESENTATIVE-valid (i.e. supplied by the closed form, `lambda_bound_derivation.h`, and not undercut by a globally valid source), the smallest such `M_r`, and how many of those fall in one of the two configurations where the composition proof fails (`lb_j == ub_j`; the follower column is touched by a GENUINE instance `=` row, with presolve-flipped-only reported separately); plus the closed form's own exposure to the same free-dual configuration. A non-zero proof-hole count prints a WARNING. Setup-only runs are enough -- everything is decided in `build_model` |
| `BEERS_SD_CAPBOUND_DEBUG` | capbound links published | never set in any of the 157 recorded runs | print-only | set/unset | Per-call capacity-bound diagnostics: link publication, presolve-remap survival counts, and each `Z -> N tightened rows` firing |
| `BEERS_SD_CAPBOUND_MUT` | capbound links published | **never** in `runs.db`; this is a mutation-test instrument | soundness instrument — bites at 0.7/0.5, not at 0.9. Do not delete: a bound that cannot be scaled cannot be proven binding | float, default 1 | **Testing only, deliberately unsound below 1.** Scales the emitted bound for mutation checking; a too-tight bound must corrupt the proven optimum, else the remap is not exercised. Bites at 0.7/0.5, NOT at 0.9 (the deployed bound has slack because `Z` exceeds `phi(y)` at most `y`). Warns loudly on stderr when != 1 |
| `BEERS_SDTEST_CAPBOUND` / `BEERS_SDTEST_CAPSCALE` / `BEERS_SDTEST_MCAP` / `BEERS_SDTEST_ZPAYOFF` | `beers-test-sd-bound` binary (ctest) | **never** in `runs.db` — exercised by ctest only | test-only probes; `BEERS_SDTEST_MCAP` established that `W(R(v))` is exactly tight as a static bound (even 75 fails on `rndgraph-80`) | test-only | `TestSdBound` probes: validate the capacity bound in its cutoff-free per-sample form; scale it for the mutation check (0.9x must fail); clamp all `M_v` to a uniform cap to measure how loose the bound really is (even 75 fails on `rndgraph-80`, so `W(R(v))` is exactly tight as a static bound); and print the vacuity diagnostic `sum_v 1/M_v` against `Phi` |

### PADM root heuristic

With `--padm` ≠ `off` (LP-LP mode only), the solver registers a HiGHS
user-solution callback. At the end of root-node evaluation
(`kExternalMipSolutionQueryOriginEvaluateRootNode4`) the fork publishes the
root LP point postsolved to the original KKT space; the callback warm-starts
PADM from its dual block (`warmstart_2nd`, skipping PADM's cold initial
solve and its HPR bound solve), runs it with a capped budget (10% of the
B&B time limit, 200 ADM iterations), and hands a bilevel feasible point
back as the first incumbent. The (x, y) and dual blocks map 1:1 between
the PADM models and the KKT model; explicit slack columns and `-R`'s `z`
auxiliaries are reconstructed from their defining rows. The in-tree PADM
runs with `strong_duality_error_tol = 1e-8` since `addIncumbent` tests each
pair side against the MIP feasibility tolerance and (with `-R`) the
`lin_sd` row absorbs the full strong-duality error of the injected point.

## `HIGHS_*` / `BEERS_*` environment variables (fork, `highs/mip/`, `highs/presolve/`, `highs/simplex/`)

All are cached on first read (one value per process).

### Reduced-cost tightening (`mip/HighsMipSolverData.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_COMPL_REDCOST_LOG` | default path | never set in any of the 157 recorded runs | print-only; the row itself notes it costs node throughput | `1` | One line per triggering call (root/node, count, gap) + root snapshot max pair reduced cost + probe summaries. Costs node throughput — off for benchmarks |

### Cutoff-driven pair probing (`mip/HighsMipSolverData.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_BRANCH_LEVERAGE_FRAC` | default path | certified in `leverage03-300` (434 curated) | **POSITIVE:** 352 = 352 solved, 0 objective disagreements; six instances move, net -50.3 s (neos-2978193-inde_50_50 -19.7 s, mushroom-best both splits -15.4 s each) against +0.21 s of residual churn | fraction, default **0.3** (the count is fixed at 8; the feature is `bilevel_leverage_branching`) | The gate fraction of leverage-promoted branching (`bilevel_leverage_branching`; mechanism, safety argument and the reason the fraction is 0.3, not 0.1, are in that row): the root probe promotes a pair when its two-sided value `min(zA, zB)` reaches `rootLP + FRAC * root_gap` |

### Complementarity propagation (`mip/HighsDomain.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_COMPL_PROP_VERBOSE` | default path | never set in any of the 157 recorded runs | print-only | set/unset | Propagation call/change counters (sampled) |

### Complementarity cuts (`beers/mip/HighsComplementarityCuts.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_COMPL_GLOBAL_STATS` | `-C node`/`both` for its counters (all counted events are node-only) | 10 runs set it — the most-used knob in the DB — but all 10 predate the `-C root` flip | print-only; under today's default it prints nothing | set/unset | Exit-time one-liner with globalization outcome counts (attempts / pooled / margin-dead / build-dead / score-dead / bpc) |
| `BEERS_COMPL_ANALYTICS` | fires on the ROOT pass — live on the default path | never set in any of the 157 recorded runs | print-only | set/unset | One-shot pair/bound analytics at the first separation call |
| `BEERS_COMPL_CUT_CHECK_SOL` | any cut pass; works in a NORMAL build | never set in any of the 157 recorded runs | **soundness instrument — do not delete.** Covers root and node cuts | file path | Reference solution for cut-validity checks (each cut is tested against it; violations by global/root cuts are only flagged VIOLATED when the reference still lies inside the current global domain, else reported as excluded-by-domain) |

### Pair-branching λ-cleanup (`beers/mip/HighsLambdaCleanup.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_LAMBDA_CLEANUP_NONCAND_W` | default path, the cleanup objective's weights | the air04 / ic97 node-count study (pin-node-lp report of 2026-10-20 on the λ-cleanup fallback to the raw pick), seeds 0-4 x 10 instances x 4 arms (native / pinlp, each with weight 1 and 1.1) | **POSITIVE in both arms:** pinlp air04 nodes median 1065 -> 167 (B&B 17.2 -> 3.9 s; native 391 / 11.7 s), ic97 solved in 600 s 2/5 -> 4/5 (native 3/5), air05-0.1 439 -> 207 nodes, eilB101 B&B 14.8 -> 11.9 s, enigma / general30 / 2AP05 / OR5x250 / xuLarge / ex9 neutral within seed noise; objectives within the MIP gap tolerance ; **PR #53 policy bisect and review (pin-node-lp reports of 2026-11-10): 1.1 kept.** At 1.1 the weight is not only a tie-break: the cleanup may accept up to 10 % more total gap to move it onto candidates, which zeroes fewer pairs; pg5_34_50_50 (native node LPs, 300 s) lost 1.05-1.13x gap on 8/8 seeds against weight 1, at 1.01 the 100k-node dual bound is back at weight 1's on 3/3 seeds and the air04/air05-0.1 gains stay (0.54 / 0.65 vs base, PR #53 review), but ic97 (0.75 vs 0.58) and nursesched-sprint02 (1.24 vs 0.87) give back most of their gain; 1.001 is too weak for ic97 (150 s), 1.03 already costs pg5. Owner decision 2026-11-10: 1.1 stays, pg5's 1.10x gap is the accepted cost | float, **default 1.1**; `1` restores the old uniform objective | Weight of a pair whose partner is nonzero but whose raw node-LP dual is already <= feastol (not a branching candidate). With equal weights the residual gap of the min-gap face can sit on candidates or on these satisfied pairs at equal cost and the solver's pivot history decides; when all of it lands on satisfied pairs every candidate's cleaned dual is 0 and the product rank falls back to the raw pick (warm pinlp cleanup: 42-50% of air04 calls, 19% of ic97 calls vs native 28-34% / 1.5%). A weight above 1 keeps the residual on the candidates among equal-gap optima and also lets a point with up to (w - 1) more total gap win if that moves mass onto candidates (PR #53 policy bisect); at 1.1 that trade is what buys ic97 and sprint02 and costs pg5. Gap zero still means every weighted dual is zero, so the overlay and the infeasibility prune are unchanged |
| `BEERS_FACE_CANON_STATS`, `BEERS_FACE_CANON_ITERS` | the `face` and `auto` branching-point strategies (HiGHS option `mip_complementarity_branching_point`, default `auto`) | campaigns 2026-10-22 on efe0803e9 (pin-node-lp espresso / lungo reports `RESULTS-efe0803e9`), 4 arms, 0 stop-the-line; selector rules from the 2026-10-21 reports on vertex-independent pair candidates and on the face-canonical selector | **POSITIVE, the `auto` strategy is the default since 2026-10-22:** lungo total 0.971x (B&B 0.965x) vs the vertex rule with pinlp, multidimensional-knapsack-interdiction (OR) 0.835x and +1 solved (OR10x500-10), big OR cells 0.31-0.72x, worst 1.15x (OR5x500-7, 13 s); with native node LPs OR 0.872x; espresso 0.997x; every other family within 0.2% because the selector does not fire. The selector without its coupled-row and ratio tests (the first version) made interKP 1.85x slower | `BEERS_FACE_CANON_STATS`: set/unset (presence-test); `BEERS_FACE_CANON_ITERS`: face-LP iteration limit, default 20000 (ctest `beers_face_iteration_fallback` sets 0) | `auto` decides once per solve, at the first tree branching: the face rule is on when the model has inequality lower-level rows, no free columns, >= 30 violated pairs at that node, >= 2 coupled follower rows (row pairs with >= 3 nonzeros), an incumbent at that node (a finite upper limit; an objective cutoff set by the user counts) and a canonical point with >= 1.05 x the vertex's violated pairs; all constants. The decision is not revisited when an incumbent arrives later. The incumbent condition (2026-11-22): `face` skips the λ-cleanup and its overlay incumbent, which is the incumbent source of the bmilplib and xuLarge families under `-r mip-lp`; without the condition (180 s, seeds 0 to 3) bmilplib_360_4 on seed 2, xuLarge500-4 on seed 0 and xuLarge500-6 on seeds 0 and 2 chose `face` and ended at the time limit without an incumbent, with it all 16 runs of these and bmilplib_460_1 solve and the 12 runs whose decision was `node` before have the same node counts; 434 campaign `-r mip-lp` 219 -> 221 solved, the 219 instances solved by both have the same node and LP iteration counts. The tightness-0.50 instances of multidimensional knapsack interdiction under `-r mip-lp` also have no incumbent at the first branching and go from `face` to `node` (25 run pairs at 300 s: no run solves in either mode, equal dual bounds, primal bounds within -1.8 % and +4.0 %, geometric mean 1.000). On, it branches on a canonical point of the node's optimal face (minimiser of a hashed generic dual-side pair-gap objective over the face) instead of the LP vertex, and the λ-cleanup LP is skipped while the face point is used. Engine contract, fallbacks and tolerances: [branching_policies.md](branching_policies.md#7-branching-point-strategies). Both knobs are process-latched: `BEERS_FACE_CANON_STATS` prints an end-of-solve `[face-canon]` line through the log (face LPs, points used / resolving / incumbents / prunes / fallbacks); `BEERS_FACE_CANON_ITERS` is a test hook for the face-LP fallback path. The strategy itself is chosen by the HiGHS option (`node` turns the face point off) |
| `BEERS_LAMBDA_CLEANUP_PV_INCR` / `BEERS_LAMBDA_CLEANUP_PV_CHECK` | cleanup pair pass | ctest `beers_lambda_sparse_identity` (default and `BEERS_LAMBDA_CLEANUP_NONCAND_W=1.3`) | same values as a full pass, bitwise | incrementality defaults on; check defaults off | `PV_INCR=0` (a full pass) is kept only as the reference arm of `check_lambda_sparse.py`. `PV_CHECK=1` compares every pass with a full pass and aborts on a bit difference; `2` is its failing control (one cached value perturbed by one ulp, the check must abort; asserted by the same ctest). |
| `BEERS_LAMBDA_CLEANUP_STATS` | default path | 1 run | print-only | set/unset | Emit the end-of-solve `[lambda-cleanup]` stats line. Gated because the feature is default-on and the line would otherwise ignore `output_flag`/`log_options` |
| `BEERS_LAMBDA_CLEANUP_DIAG` | default path | never set in any of the 157 recorded runs | print-only | set/unset | One-shot `[lambda-cleanup-build]` closure report (float cols, seeds, rows, fixed support, unmapped pairs) at structure build |

### Lambda-side node probing (`beers/mip/HighsLambdaProbe.cpp`)

**Constants, no knob (since 2026-11).** The cheap deep-probing work share is
0.1 of the node LPs' work (`HighsLambdaProbeWorker::kDeepShare`; raised from
0.05 with the #53 policy bundle; the eight-seed bisect of that bundle showed
no robust effect of the raise alone, measured with the PR #49 node-LP engine
only). The survivor skip (a candidate that survived its shallow probe at an
ancestor is not probed again in the descendants while the mean deep work per
deep probe is at least 700 work units (since 2026-11-15; 128 in the `getPropWork`
unit before), for up to 250 generations; `kSurvivorMaxAge`,
`kSurvivorMinDeepWork`) is always on; `[lambda-probe-stats]` counts it as
`survivor-skips`, and ctest `beers_policy_gate_survivor` requires it to fire.

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_LAMBDA_PROBE_STATS` | `bilevel_lambda_probing` on; every probed tree-node evaluation | diagnostic; local Mac controls 2026-10-15 | print-only, no decision reads it | nonzero enables, **unset/0 = off** | Prints one `[lambda-probe-stats]` line at exit: evaluations reaching the probe after the incremental skip, probed evaluations, candidates, tier-1 pins, shallow and deep probes, refutations, pins applied, the gates' probe work (`getScanWork` deltas plus one unit per pair scanned; `getPropWork` before 2026-11-15), an FNV fingerprint over each probed evaluation's candidate count, propagation work and pinned pairs in call order, the wall time inside `lambdaProbeNode`, and `prefiltered`, the pairs the dual-side pre-filter ruled out without evaluating them (the clamped dual value, the dual column's upper bound and the open primal side are tested before `complementarityPairValue`; [contract](lambda_probe_propagation.md)), then `gated` (evaluations probed while the yield gate is closed), `gated-capped` (those whose candidates `kGatedCandCap` cut to 256) and `gated-found-max` / `gated-probed-max` (the largest candidate count of one gated evaluation before and after the cap; asserted by `beers_policy_gate_gated-cap`). The counts and fingerprint compare runs bit for bit at `-j 1`; at `-j >= 2` they are process totals of every search and the fingerprint mixes threads in arrival order. The wall time and `prefiltered` are the only fields excluded from identity comparisons; the wall time is the only clock and no gate reads it. |

### Other fork hooks

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_BNB_TRACE` | default path | never set in any of the 157 recorded runs | assertion channel, not a perf lever | set/unset (presence-test) | **Corrected 2026-09-10 — it is not a trace.** All three uses (in `HighsSearch.cpp`) print one anomaly warning, `[bnb] !!! int-flip cont col ...`, when a branching integrality flip lands on a continuous column. It is an integrality-flip assertion channel and prints nothing on a healthy run |
| `BEERS_NODE_STACK_CHECK`, `BEERS_NODE_STACK_STATS` | default path, every node queue (`mip/HighsNodeQueue.*`; plain MIP and sub-MIPs included) | not in `runs.db`; the self-check ran clean on the beers ctest suite and on node-limited trees of 25+ instances (the 2026-11-17 report on the shared-prefix node queue in the `pin-node-lp-20261018` campaign directory) | diagnostics, not performance levers | `BEERS_NODE_STACK_CHECK`: an on word or nonzero number enables, unset or `0` / `off` / `no` / `false` leave it off (the shared parser; until 2026-11-19 every value not starting with `0` enabled it, `off` included); `BEERS_NODE_STACK_STATS`: set/unset (presence-test) | An open node's domain-change stack is stored in the queue's path tree: the search's raw stack goes into a tree of segments (compacted stretches of the stack, split where a later stack leaves one), a queued node references only its last segment, siblings share every common segment, and the reduced stack is materialised on pop. The per-column index keeps one record per stored entry; the counts (`numNodesUp`/`numNodesDown`), the global-bound prune and the global-bound deduction read it exactly. The solving report's `Open nodes` line counts the distinct stored entries, their index records as keys, and segment headers in its bytes. `BEERS_NODE_STACK_CHECK=1` compares every node the search queues against `HighsDomain::getReducedDomainChangeStack`, every pop against the stack the node was queued with, and, on every emplace while fewer than 256 nodes are queued and on every 256th after, the per-column index (counts, histograms, record sums) against the open nodes' materialised stacks; it aborts on a mismatch. It is a runtime check (no assert build needed) and costs O(stack) per emplace plus the index scans; ctest `beers_node_queue_self_check` runs it on a 1,400-node tree. `BEERS_NODE_STACK_STATS` prints the queue's heap bytes per open node when a non-empty queue is destroyed. |
| `BEERS_PRESOLVE_TIMING` | default path, `-j 1` (file-static) | never set in any of the 157 recorded runs | print-only, but it is the instrument the whole presolve-perf front was measured with (`presolve-perf-300`: supportcase19 presolve 50.8 → 7.9 s) | set/unset | Per-phase presolve timing to stderr after each `HPresolve::presolve` call, reported as DELTAS since the previous report so the upper-level / lower-level / KKT / restart presolves read independently (`presolve/HPresolve.cpp`). Five lines: `compl-timing` (whole call, tighten fixpoint, C2 scratch FBBT, pair release, complementarity probing), `c5-timing` (vacuous-dual release: scans / certificate tries / dirty-set memo skips / releases), `generic-timing` (fastPresolveLoop with call+iteration counts, aggregator, parallel rows/cols, sparsify, strengthen), `fastloop-timing` (the loop's own generic sub-passes) and `maploop-timing` (everything else, including `initialRowCol` and `mainLoop`, which together account for the whole call). Two further lines: `work-counters` (per-primitive totals -- `link`/`unlink`, `storeRow` calls and nonzeros walked, `updateColImpliedBounds` rows and nonzeros, `findNonzero`, and `reinsertEquation` calls vs re-keys actually performed) and one `phase-yield` line per phase that consumed measurable time, giving its wall clock, call count and the rows/columns/nonzeros it actually removed -- the column that shows which families are doing no work at all. `set-input` and `shrink+CSC` print `-` for the yield columns: the first reduces nothing by construction and the second resets the deleted counters inside its own scope |
| `BEERS_PRC_STATS` | default path, `-j 1` (file-static) | never set in any of the 157 recorded runs | print-only; found the hash-zero degeneracy (one 25.9k-row bucket doing 335.8M all-pairs comparisons, 100% refused) | set/unset | Per-call `detectParallelRowsAndCols` statistics to stderr: time split (hash build, itself split into alloc / step-1 scan / index-power table / step-2 mixing, then column side / row side), live and member counts, candidates visited, largest bucket, refusals by rule, parallel checks and reductions achieved, for each of the up-to-5 calls. A third `CHANGE` line gives the nonzero count (and how much of it sits in complementarity rows / member columns) plus a change witness against the previous call on the same `HPresolve` object: how many live rows/columns have a bit-identical hash, how many nonzeros sit in the rows that changed, and how many rows/columns the call as a whole deleted. Used to find the hash-zero degeneracy (every row whose nonzeros all sit in singleton columns hashed to 0, giving one 25.9k-row bucket doing 335.8M all-pairs comparisons, 100% refused) and to establish that repeat calls re-hash an essentially unchanged matrix. File-static like `BEERS_PRESOLVE_TIMING`, so only meaningful at `-j 1`; the witness keeps two hash vectors alive across calls, so it also costs memory |
| `BEERS_PROBING_TRACE` | default path | never set in any of the 157 recorded runs | print-only | set/unset | Presolve probing trace (`presolve/HPresolve.cpp`) |
| `BEERS_USERSOL_NODE_FREQ` | internal transport — `setenv`'d by `setup_root_heuristics` on the default path | set by the solver itself in every run with node PADM on (151 of 157); never set by hand | not a user knob: reading it as one is a documentation trap | int, default 0 | Publish the node LP point (postsolved to the original space) to the user-solution callback at every K-th evaluated open node, via the fork-added `kExternalMipSolutionQueryOriginDive` origin fired from `HighsSearch::dive`. The count spans all tree workers; under the parallel lock (more than one worker) a point for the heuristic hook is deferred to the next sync of the parallel tree, while a plain user callback is skipped there (parallel_tree_search.md, "The node-heuristic hook"). Set automatically by `setup_root_heuristics` from `bilevel_padm_node` |

## Previously undocumented knobs (added 2026-09-10)

93 knobs read by the tree had no row in this file until now.  They are
grouped by subsystem below and follow the same column convention.

### Complementarity presolve rules (`presolve/HPresolve.cpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_DEBUG_PRESCAN` | whenever the C6 prescan fires | never set | print-only | set/unset (presence-test) | Prints the prescan's infeasibility certificate |
| `BEERS_COMPL_FBBT_ROUNDS` | default path | never set in `runs.db`; **ctest sets `BEERS_COMPL_FBBT_ROUNDS=0`** | no aggregate A/B; `propagation_hardening.md` records that sweeping it did NOT implicate it in the known wrong answers | int, **default 2**; `0` restores one-level certificates | Scratch (C2) FBBT rounds run before the pair rules of each tighten call (`complFbbtRounds` in `HPresolve.cpp`) |
| `BEERS_COMPL_FBBT_LOG` | default path | never set in any of the 157 recorded runs | print-only | set/unset (presence-test) | Per-fixing evidence log, in ORIGINAL indices, for the complementarity tighten rules (`complFbbtLog` in `HPresolve.cpp`) |

### Heuristics: greedy, rounding, node budgets (`beers/core/*`, `kkt_heuristics.h`)

Everything in this section is additionally gated on the `lp-lp` model:
`KktReformulation::setup_root_heuristics` disables greedy/completion, rounding,
root and node PADM, DVS and user heuristics outright under the internal
`-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`) when the leader has integer columns;
without them the `mip-lp` model is the `lp-lp` model and nothing is disabled
(issue #104).
**No run in `runs.db` uses `-r mip-lp`**, so that gate has never removed
anything in the runs this file's columns measure.

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_GREEDY_DEBUG` | default path | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 | `[greedy-dbg]` seed / move / C1.d / follower-status traces, plus the per-seed budget (`phase / n_seeds / time_cap / remaining`) and each follower solve's `limit=` vs actual wall -- the pair that diagnosed the cumulative-clock bug above (`bilevel_greedy.h`) |
| `BEERS_FC_DEBUG` | default path | new 2026-09-14 | print-only | `0`/`1`, default 0 | Per-run `[greedy-root]` completion trace on **stderr** (`CoutSilencer` swallows `cout` on this path): which leader seed won, the number of coupling rows, and the tie-break's own accounting -- `seed=`, `coupling_rows=`, `hpr=`, `total=` (the `lp2_*` counters went with LP2) |
| `BEERS_ROUND_DEBUG` | default path | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 | `[round-dbg]` traces (the polish line prints status, objective, simplex iterations, LP-interface work and the `wall_limit` the solve got, all from the `LpSolveResult`/`LpSolveRequest`, so on every backend; `polish skipped: fire deadline reached` when a fire's wall deadline has passed before a solve) plus polish-model `output_flag` (`bilevel_rounding.cpp`) |
| `BEERS_HEUR_POOL_FRAC` | default path | new 2026-09-15 | **THE knob of the root-heuristic budget redesign, and the value is measured.** The pool is a SOFT budget for the whole consecutive chain (completion -> polish -> PADM), sized as a fraction of the B&B limit and checked BETWEEN engines. Sizing evidence, root-heuristic seconds at `-t 300`, objective identical in every cell: `tbfp-network_0_100` 33.3 / 15.2 / 8.4 at k = 0.10 / 0.05 / 0.02 (`bd131ac21`: 8.6); `eilA101-2_0_100` 32.7 / -- / 6.8 (tip 6.9); `supportcase6_0_100` 43.3 at k=0.10 (tip 4.1). The larger pools bought 25-40 s of PADM and bound-move sweep per instance and changed NO objective. **Raised 0.02 -> 0.05 on 2026-09-15 (user decision).** That sweep was taken with ROUNDING OUTSIDE the budget, i.e. against an incomplete chain, and the rounding tax is real (9.17 s on `neos-5104907-jarama_0_100`). Be clear about what this raise does and does not do: rounding is still OUTSIDE the budget at the shipped default, because `BEERS_HEUR_ROUND_BUDGETED` ships OFF (producer and improver want opposite treatment). So the raise makes room AHEAD of the rule that will bring rounding in rather than buying slack that is already being consumed; what it costs meanwhile is bounded by the sweep above, where the two capped engines expand into a bigger pool and change no objective | float, **default 0.05** (15 s at `-t 300`); a number `<= 0` reverts to the legacy root-work formula below; a non-number (`off` included, which used to select the legacy formula) warns and keeps 0.05 | Soft chain budget as a fraction of the nominal B&B allowance, floored at 2 s. Deterministic mode sizes and charges it in backend work seconds for every producer; wall mode uses wall seconds. PADM's share (padm-root / padm-alt, cap = what is left of the pool) binds inside its block solves in deterministic mode since 2026-11-15: every LP block solve is tick-clamped at 1x the remaining PADM budget, so one stalled solve can no longer run to the deadline (neos-1337307_0_100 seeds 1-2: 298 s of PADM on the 15 s pool before, 15.0 work-s / 24 s wall after; [determinism.md, "Root-PADM work budget"](determinism.md#root-padm-work-budget-inside-block-solves-2026-11-15)). The 2026-09-19 wall-pool compromise is superseded by the repeatability policy in [determinism.md](determinism.md). |
| `BEERS_ROUND2_DIFF` | default path | new 2026-09-17 | print-only | `0`/`1`, default 0 | `[round2-diff]` on **stderr**: one line per rounding fire with FNV-1a fingerprints of its input point, its output point, and -- the direct instrument -- the polished candidate's PRODUCER (`src=`) and in/out point fingerprints. Comparing OUTPUTS is the wrong instrument and this was learned by running it: on `general30-20-10-20-20-10` the control arm's two fires agree on input (the `polish_bounds` half of this observation is no longer reproducible -- `bounds_fingerprint()` was deleted with round-relax) but their objectives differ at 1e-13 and the output fingerprints differ, because `polish_` is a persistent `Highs` and the second solve warm-starts from a basis the intervening `round-cand` fires moved. That is path dependence, not information. `src=` answers the actual question |
| `BEERS_HEUR_ROUND_BUDGETED` | default path | new 2026-09-15 | **A DIAGNOSTIC ARM, NOT THE INTENDED DESIGN -- ships OFF, and the reason is structural.** `round-cand` is the only part of the chain outside the budget: it sits AFTER the final `budget_check()`, tests only `rounding_enabled_` and `stopped_at_bound`, and its wall never accrues to `heur_spent_`. Measured on `neos-5104907-jarama_0_100`: the chain skipped `padm-root` to save 2.93 s and then spent 8.24 + 0.93 = 9.17 s on rounding anyway. But `round-cand` is an IMPROVER -- it loops over every found candidate and re-solves the leader objective over the region that candidate's own complementarity pattern defines, and the candidate is feasible for that region, so the polish can only match or beat it. Unconditional is what an improver should be. So this knob exists to MEASURE the tax and the default stays at the shipped behaviour until the created-vs-improved split (see `BEERS_HEUR_INJECT_DEBUG`) says what the real rule is. (The PRODUCER lane it used to share this check with, `round-relax`, is deleted.) | `1` runs the between-engine `budget_check()` here, **default 0 (byte-inert: with the knob off it is not called at all, so the chain's closing log line is unchanged)** | Put the candidate polish under the same between-engine `budget_check()` as the rest of the chain (`kkt_heuristics.cpp`, `RootHeuristicPass`) |
| `BEERS_HEUR_ATTR` | default path | new 2026-09-17 | print-only | `0`/`1`, default 0 (**implied by `BEERS_HEUR_INJECT_DEBUG`**) | `[heur-attr]` on **stderr** (`CoutSilencer` swallows `cout` here, and the B&B table goes to `cout`, so the two never interleave): **one line per ENGINE per instance**, fixed field order and fixed field count, so a 400-instance sweep aggregates with one `awk`. `BEERS_HEUR_INJECT_DEBUG` alone answers "who won the injection" -- one line per PASS, which cannot say what the engines that did NOT win were worth, and that is exactly what a diminishing-returns rule has to know. Fields: `phase=` (`root` \| `sepa`), `engine=`, `secs=`, `found=`, `obj=`, `verdict=`, `entry=`, `best_before=`, `d_entry=`, `d_best=`; undefined objectives print `inf`. **TWO reference points, deliberately.** `entry` is the incumbent as the PASS started and decides `verdict` (`NONE` \| `CREATED` \| `IMPROVED` \| `DOMINATED`). `best_before` is the best objective in hand when THAT engine started -- entry plus every earlier engine's find -- and it is what makes re-derivation legible: on `tbfp-network_0_100` every engine reports `CREATED 67.9797` against `entry=inf`, and only `d_best=0` says that `greedy-sweep` spent 4.20 s re-deriving `greedy-root`'s own answer. No instance field: a sweep writes one log per instance, so prefix with the filename (`for f in *.log; do sed -n 's/^\[heur-attr\] /'"${f%.log}"' /p' $f; done`) (`kkt_heuristics.h`, `emit_attribution`) |
| `BEERS_HEUR_INJECT_DEBUG` | default path | new 2026-09-15 | print-only | `0`/`1`, default 0 | `[heur-inject]` on **stderr** (`CoutSilencer` swallows `cout` here): which candidate won the injection, its objective, and whether the win **CREATED** the first feasible point (entry bound infinite) or **IMPROVED** one that already existed, with the delta. Not cosmetic: both complementarity probes are hard-gated on an incumbent existing (`HighsMipSolverData.cpp`) and `upper_limit` only ever drops in `addIncumbent`, so a better incumbent is a tighter cutoff and refutes strictly more pairs. Any rule that skips a producer has to know which of the two it is skipping . **Implies `BEERS_HEUR_ATTR`**, so one knob turns on the whole picture: the winner line plus one line per engine |
| `BEERS_HEUR_COMPLETION_UNCAPPED` | default path | new 2026-09-15 | **POSITIVE, and it is the delta that buys the primal.** The greedy `COMPLETION` phase and the follower completion are now bounded only by the wall deadline (and the effort left), never by the pool. A follower LP cut off mid-solve yields NOTHING — `follower status 8`, then `greedy-root --` — so truncating does not save work, it destroys the work already done. Measured on `-t 300`: `neos-5104907-jarama_0_100` greedy-root finds 54500.8814088 where the run with no primal at all on `origin/bilevel` reported `--`; `eilA101-2_0_100` / `tbfp-network_0_100` / `supportcase6_0_100` are now found by greedy's OWN completion (1.81 s / 1.01 s / 2.1 s) and not only by `fc-root`. The cost still accrues to `heur_spent_`, so the chain's soft budget still sees it — the between-engine check is where it is paid for. | `0` restores the pool draw for completions, **default 1** | Completion phases are never truncated mid-run (`kkt_heuristics.h` `greedy_compute_root` / the greedy completion) |
| `BEERS_NODE_HEUR_START` | default path | never set in any of the 157 recorded runs | no measurement recorded | float, **default 5** | Warm-up gate: no node heuristic fires before this much heuristic-clock work (`kkt_heuristics.cpp`) |
| `BEERS_NODE_HEUR_DRY_MAX` | default path | never set in any of the 157 recorded runs | no measurement recorded | int, **default 8** | Consecutive dry Dive callbacks after which the built-in node heuristics latch off (`heuristic_manager.h`); the `[node-heur]` status message requires `-V`. User-defined node heuristics keep their own budgets and continue running |
| `BEERS_PADM_PROBE` | default path | introduced as the "PADM tick progress probe" in the `heur-budget-300` bundle (332 vs 329); resized by the second round of the scan-charged PADM tick study (2026-11-11, `-t 300`, seeds 0-4, both orders, 0.25/0.33/0.4/0.5 under the scan-charged PADM measure) | **0.4**: smallest fraction restoring nursesched-sprint02's root 1089.5/1090.5 on every seed (0.25 lost it, B&B 5.2x; 0.33 3 of 4 seeds); neutral on the espresso instances whose probe fires (same incumbents, B&B 0.98-1.01), dead runs +1.0-2.0 s wall | float, **default 0.4** (0.25 before 2026-11-11); `0` disarms | Fraction of padm-root's budget after which a run that has closed zero ADM alternations is aborted (`kkt_heuristics.h`, `padm_run_root`) |
| `BEERS_COUPLING_DIAG` | default path | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 | Prints the greedy coupling-gate numbers (`ul_rows`, rows with LL vars, `coupling_frac`) (`heuristic_manager.cpp`) |
| `BEERS_STRATCUT_DIAG` | default path, `bilevel_strategy_value_cuts` on | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 | `[stratcut-diag]`: strategy-value family-cut violation at the root LP and up to 20 node LPs (`kkt_heuristics.cpp`) |

### Deterministic effort (`beers/core/det_effort.hpp`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_DETERMINISTIC` | bilevel driver and budgets | historical measurements below predate the completed policy | Backend-local repeatability; no cross-backend budget calibration or new performance claim | `0` uses wall budgets, **default 1 at every thread count** | Selects backend work budgets independently of thread count. Single-thread runs use serial scheduling; parallel runs retain work budgets but are not deterministic. Backend work caps and pools independent of preparation/phase wall time. Single-thread runs with fixed build/backend/seed/settings repeat before the global hard wall deadline binds. User callbacks must themselves be deterministic. [Contract and history](determinism.md) |
| `BEERS_TICKS_PER_SEC` | deterministic budgets | historical HEkk calibration | cross-backend comparability is deferred | finite positive float, **default 2.1e8** | Policy work units per nominal budget second, in HiGHS ticks. |

### Root complementarity probe internals (`mip/HighsMipSolverData.cpp`, `ProbeEnvConfig`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_PROBE_TRACE` | default path | never set in any of the 157 recorded runs | print-only (the `probeEnv().trace` sites plus the `trace_time` accumulators) | set/unset (presence-test) | Stderr probe traces (`ProbeEnvConfig` in `HighsMipSolverData.cpp`) |
| `BEERS_SEP_TRACE` | default path | never set in any recorded run | print-only diagnostic added with the probe-efficiency work (8415b4d6d); used to show why no separation stall fires (the bound creeps by ~1 per round, so neither the direction stall nor the bound stall triggers) | set/unset (presence-test) | Stderr trace of the root separation loop |
| `BEERS_COMPL_ROWDIRTY_CHECK` | default path (row-pair propagation) | never set in any recorded run | debug cross-check: recomputes the full scan and asserts the dirty set found the same pairs. Expensive; diagnostic only | set/unset (presence-test) | Validates the row-pair dirty set against a full rescan (`HighsDomain.cpp`) |

#### Probe efficiency configuration (added 2026-09-11 → 09-15, branch `probe-efficiency`)

The **recommended configuration** of the probe pass -- dead-tail abort,
propagation-only sweep, probe reduced-cost fixing, iteration cap 200,
cap-out pause after 3 capped solves -- is fixed in code since 2026-11-19
(`kProbeTailMin`, `kPropsweepWork`, `kProbeIterLimit`, `kProbeCapout` in
`HighsMipSolverData.cpp`; the sweep and the reduced-cost fixing always run
with the probe).  It was measured together on the full curated set as `probe-eff-300` (2026-09-15, vs
baseline `dualpin-300`): **352 = 352 solved, identical 298/54/82, 0 objective
disagreements**, sgeo(1) 1.42 → 1.41, sgeo(10) 2.70 → 2.68 — i.e. flat in
aggregate — but geomean **probe time 0.68** and total time 0.91 on the 45
both-optimal instances that run a probe pass ≥ 0.5 s. All five became DEFAULT ON on 2026-09-17, which is the exact combination
every 434-instance measurement above was taken with. Note the aggregate is
carried almost entirely by the iteration cap: against `dualpin-300` the rest
of the configuration alone is sgeo(10) 2.70 -> 2.68 (-0.7%, noise) and
adding the cap of 200 takes it to 2.58 (-3.7%). The config's value is as the carrier those results were
measured on, plus probe wall time: roughly half the curated set never runs a
meaningful probe pass
(of 323 instances measured: 91 solved at the root, 34 infeasible, 7 with no
pairs after presolve), so the aggregate cannot move.

### Root primal stack: dual-vertex search, complementarity RINS (added 2026-09-25, branch `root-primal`)

Three root primal heuristics, all default
ON (`beers/core/root_primal.hpp`).  Mechanisms, measurements and the dead ends are in `heuristics.md`
("Root primal stack").  **Budgets:** every budget of the stack is in the
unit every heuristic budget uses -- EFFORT seconds under
`BEERS_DETERMINISTIC` (default on at every thread count: backend work at the calibrated tick
rate, every LP tick-clamped, the `-t` wall only a safety net), wall seconds
with `BEERS_DETERMINISTIC=0`.  The historical specialized work models were calibrated on the M2 laptop.
This calibration does not extend to pristine upstream; backend-local work
budgets are not yet comparable across engines.  DVS points
publish under `Src` letter **`W`** ("Dual vertex search" in the Src
legend; "DVS (seeded)", "DVS (root LP)", "DVS (no point)" in the root
heuristics table -- the suffix names WHAT THE WALK IS SEEDED FROM, which
is the real difference between the three: an existing bilevel-feasible
point, the root LP vertex, or nothing at all (feasibility phase first).
"DVS (lane)" (`dvs-lane`) is the seeded walk once more, from a root PADM
lane's point (`bilevel_padm_lanes`) when that beats the chain's own source.
It deliberately does not name the call site: `dvs-fallback`'s early call
point fires inside the lane, ahead of PADM, so a position-based name
would be wrong for it).  CLNS publishes under **`N`** ("Complementarity RINS"; row
"CLNS").  It used to arrive as the generic **`H`** because it publishes
through a `HighsSearch` dive, which made it indistinguishable from a stock
HiGHS heuristic -- on the 434-instance `rpv2-300` run `H` owned the node-0
incumbent on 45 instances, 33 CLNS and 12 upstream.  Its table row is
printed by the ladder itself, so it sits where the ladder RUNS: after the
root chain's table, before the complementarity probe.

**The stack is DEFAULT ON.**  Its switches are the options
`bilevel_dvs_seeded`, `bilevel_dvs_root_lp`, `bilevel_dvs_no_point`,
`bilevel_clns` and `bilevel_root_dual_overlay` ([Feature
controls](#feature-controls); the umbrella `bilevel_root_heuristics` turns
off the whole root chain): `bilevel_clns=off` is the stack without CLNS,
`bilevel_dvs_seeded=off` without the seeded walk.  The remaining
configuration is read in one place, `beers/core/root_primal.hpp`, where
each default IS the shipped value (the "MID" configuration of
`heuristics.md`, "Runtime budget pass").

The per-call cost lines print with `-V` or
`BEERS_ROOT_PRIMAL_LOG=1` only, like every other bracket-tagged diagnostic.

Measured (M2, `-j 1`, primal-lab, the MID configuration against the same
binary with every knob off): miss99 (-t 60) root_opt/root1 1/31 -> 68/80,
rest60 (-t 120) root_opt 163 -> 160 (the three "losses" are root points
BETTER than the reference optimum), noprim24 (-t 300) no_primal 20 -> 16;
own effort of the stack 22 s on miss99, 19 s on rest60, 28 s on easy.txt
(279 instances).  motherbase curated-espresso 155: root optimum 77 -> 110,
runtime +0.7% sgeo(1) / -0.8% sgeo(10), 138 = 138 solved.

| Variable | Gate | Values | Meaning |
|---|---|---|---|
| `BEERS_ROOT_PRIMAL_LOG` | any part | `0`/`1`, default 0 (`-V` implies it) | One line per call with the heuristic's own cost: `[dvs-seeded]`, `[dvs-rootlp]`, `[dvs-nopoint]` (LPs, LP iterations, simplex ticks, `eff=` effort, `time=` wall), `[clns]`, `[root-overlay]`, `[root-stack]` |
| `BEERS_DVS_TIME` | seeded DVS and lane | effort s, **default 1.0** (`0`/`off` gives a zero cap) | Cap per call |

Fixed values that used to be knobs (2026-09-26 review, `rev2-design`):
DVS walk parameters (tabu patience 300, 30 fresh LPs per move scanned in
residual order with first improvement, 3 degenerate moves, 5000 moves;
the dry window checked per candidate), the lane's relative dry window and
its expensive-root-LP skip (4x), the fallback's start presolve / dual-start
IPM, CLNS strict pinning and its 100-node dry stop, the overlay clamp
(0.02) and minimum root LP (4 effort s since 2026-11-24, 20 before), and the wall safety factor
(`kHeurWallFactor` = 5, `root_primal.hpp`).  The measurements behind them
are in `heuristics.md`.

### Node complementarity-cut tuning (`-C node`/`both` only)

**This is the block the owner is asking about.**  Node separation was the
shipped DEFAULT until 2026-09-09, so these knobs were live in 140 of the 157
recorded runs — but since the flip nothing reaches them, `-C node`/`both` has
**never** been passed explicitly in any recorded run, and the mechanism they
tune carries an explicit negative: removing node separation entirely
(`nonodesep-300`) was a small aggregate WIN (351 = 351 solved, sgeo(10) 2.68 v
2.75), and `globonly-300` measured the local rows at "worth ~−0.3% = nothing"
with trees growing almost everywhere but wall clock not following, i.e. the
cuts cost what they save.

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_CUTUSE_WINDOW` | detector runs on the default path, but **both consumers are inert there** (one kills node cut generation, already off; the other shortens the plunge limit only at `max_num_workers > 1`) | 1 run (`nodecutoff-177`, `=1`) | **the mechanism carries a negative:** the `[cutuse]` detector was found to be judging node cuts on a structurally impossible signal; with the signal corrected the latch fires 16 → 5 (`localcut-300`), i.e. cost-blind-harmful cuts stay on. The detector has no cost term | int, **default 50** | Rounds before the detector latches `cutuse_phase_` (`HighsSeparation::separationRound`) |
| `BEERS_CUTUSE_MINFRAC` | same as `BEERS_CUTUSE_WINDOW` | 4 runs (`nodecutoff-177` `=1.0`, `gaudit-cutuse` `=0` ×3) | same as `BEERS_CUTUSE_WINDOW` | float, **default 0.15** | Improving-round fraction below which `cutuse_phase_` latches to 2 (`HighsSeparation::separationRound`) |
| `BEERS_CUT_DIAG` | counters fire on both passes; print-only | never set in any of the 157 recorded runs | print-only | unset / set / `2` for per-cut `[cutrow]` lines | `[cutdiag]` exit summary (`HighsComplementarityCuts.cpp`) |
| `BEERS_CANDSTAT` | `-C node`/`both` — **every increment is `!atRoot`** | never set in any of the 157 recorded runs | print-only, and under today's default it prints an all-zero line | set/unset (presence-test) | `[candstat]` candidate accounting (`HighsComplementarityCuts.cpp`) |
| `BEERS_FLOORSTAT` | `-C node`/`both` — incremented only inside `selectNodeCuts` | never set in any of the 157 recorded runs | print-only; nothing prints under today's default | set/unset (presence-test) | `[floorstat]` score-floor accounting at exit: node rounds, candidates, the share that cleared the floor, rounds where all passed (the "relaxed-to-half" count of the deleted floor mode 1 is gone) |
| `BEERS_DEPTHSTAT` | `[depthstat-cut]` is node-only; **`[depthstat-round]`/`[depthstat-loop]` DO fill on the default path** (`HighsSeparation.cpp`) | never set in any of the 157 recorded runs | print-only | set/unset (presence-test) | Two histograms (`HighsComplementarityCuts.cpp` and `HighsSeparation.cpp`) |
| `BEERS_DBGSOL_LPSCAN` | **`HIGHS_DEBUGSOL` build** AND `debugSolActive` | not recorded — `runs.db` has no build-type column; no recorded run is a DEBUGSOL build | soundness instrument | `0`/`off` disables, **default off** (shared word parser, latched once in a `static`) | Scans all LP cut rows against the DebugSol reference (`HighsComplementarityCuts.cpp`) |

### Node LP, propagation and simplex (`mip/HighsLpRelaxation.cpp`, `HighsDomain.cpp`, `simplex/`)

The in-tree LP solver is pristine HiGHS 1.15.1 plus work counters, three
correctness fixes, a debug-level gate and the bilevel code
([untuned_lp_side.md](untuned_lp_side.md)); it has no tuning switches. The
`BEERS_PROP_*_SHADOW` diagnostics below are MIP-domain code.

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_PROP_ROW_SKIP_SHADOW` | every entry the pre-test examines | diagnostic; local controls and `beers_lambda_probe_propagation_identity` | shadow only, no speedup | nonzero enables, **unset/0 = off** | Evaluates the row pre-test of `HighsDomain::propagateRowUpper/Lower` without skipping and prints `[prop-row-skip-shadow] tests / would-skip / mismatches` at exit (and `[prop-row-inf-skip-shadow]` for the one-infinity pre-test); a mismatch is a would-skip entry the full computation accepted. The pre-test skips an entry whose possible bound move `slack / \|a\|` covers the column's whole range and exceeds `epsilon` (plus the relative-improvement clause and the one-infinity side's infinite entry), with a `1e-12` relative margin, so deductions, their order and `prop_work_` are those of the full loop ([contract and measurements](lambda_probe_propagation.md)). While a shadow runs, a row whose two sides both propagate is scanned per side instead of once (`propagateRowBoth`), so the shadows also check the one-scan path. The identity oracle of ctest `beers_lambda_probe_propagation_identity`. |
| `BEERS_PROP_FUSED_CAPACITY_SHADOW` | every fused scan | diagnostic; local controls and `beers_lambda_probe_propagation_identity` | shadow only, no speedup | nonzero enables, **unset/0 = off** | Recomputes the capacity threshold in `recomputeCapacityThreshold` after every fused propagation scan (`HighsDomain::propagate()` computes it inside the first full scan of a model row), keeps the recomputed value and prints `[prop-fused-capacity-shadow] checks / mismatches` (bitwise) at exit ([contract](lambda_probe_propagation.md)). The identity oracle of ctest `beers_lambda_probe_propagation_identity`. |
| `BEERS_PROP_ROW_ANCHOR_SHADOW` | every anchored long-row lookup (`HighsDomain::anchoredRowScan`: model rows of >= 1024 entries whose scanned sides each have one infinite contribution) | ctest `beers_policy_gate_anchor` (nexp-150-20-8-5_0_100, 300 nodes: 8553 lookups on sp98ic_0_100, 3642 on nexp at 100 nodes, 0 mismatches) | shadow only, no speedup; assert-enabled builds always run the check | nonzero enables, **unset/0 = off** | Compares every anchored lookup with a full scan of its row (capacity threshold and the single infinite entry of each scanned side) and prints `[prop-row-anchor-shadow] lookups / mismatches` at exit. The anchored scan itself has no switch: it is bitwise the full scan by construction, see [lambda_probe_propagation.md](lambda_probe_propagation.md) |
| `BEERS_COUPLING_STATS` | default path | never set in any of the 157 recorded runs | print-only | set/unset (presence-test) | Per-node-LP Schur-border coupling histograms at exit (`HighsLpRelaxation.cpp`) |

### SD root aggregation (`beers/mip/HighsSdRootAggregate.cpp`)

`addSdRootAggregateModelRows` is called unconditionally from
`finalizeRootModel()`, self-gating only on `submip` and `tmpl.aggregate_root`,
so the first four rows below tune the LIVE DEFAULT path.

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_SD_ROOT_AGG_DEBUG` | default path | never set in any of the 157 recorded runs | print-only | `0`/`off` silent (shared word parser at the two `HighsMipSolverData.cpp` sites, a level read in `HighsSdRootAggregate.cpp`); `>=2` prints the full support | Corner-row dumps and `runSetup` infeasibility dumps (`HighsSdRootAggregate.cpp`, plus two sites in `HighsMipSolverData::runSetup`) |
| `BEERS_SD_GATE_MIX` | default path (the SD block coverage gate) | never set in `runs.db`; ctest `beers_synth_gatemix` (default arm) and `beers_synth_gatemix_classicgate` (`=0`) cover both verdicts | **correctness fix, expected performance-neutral:** the classic gate demanded a classic overestimator (OE1/OE2, both needing a finite `C_p x` box) per link, so it discarded the whole `-R` block whenever a link's `C_p x` box was open but its `D_p y` box closed — although the template already carries and `HighsSdRootAggregate` already emits the compl-substituted C1/C2 forms for exactly that link. On the curated 434 the fix is inert by construction: without a lambda range every newly-acceptable link has a FREE dual, so C1/C2 (which need a finite lambda corner) decline too, and `bmilplib_110_10`/`410_8` are unchanged. It changes the verdict only where a link has an open `C_p x` box, a closed `D_p y` box AND a finite lambda corner (`synth_gatemix`; neos-1122047 under an oracle that supplied finite lambda boxes, a measurement hook no longer in the code: 30600 links, 28390 compl-only, all skipped by the classic gate) | `0` reverts to the classic-only (OE1/OE2) gate; **default 1** | A link is covered when ANY of the four families covers it: classic OE1/OE2 (finite `C_p x` box) or the compl-substituted C1/C2 the template always carries (finite `D_p y` box). Applied by the root gate in `deriveSdBlockAndCorners` (`HighsSdRootAggregate.cpp`) -- the build-time gate `first_uncovered_sd_link` is deleted -- and by the stored-box protection policy (`sdTemplateCoveredOnStoredBoxes`); each accepted link then really gets an emitted facet, so no term is silently dropped |

### Diagnostics and internal transport

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_ALLOW_MIP_LP` | `-r mip-lp` (CLI) and `RelaxationMode::MIP_LP` (`KktReformulation` constructor) | never set in any recorded run (added 2026-11-26, issue #105); tests: ctest `beers_relaxation_gate`, `beers_unit_relaxation_gate` and every ctest that runs `mip-lp` | **internal switch**, no feature control: `mip-lp` is experimental (issues #104, #82) and not offered to users | **fails closed** (`beers_env_switch`): on = `1`, `on`, `true`, `yes` (any case) or any nonzero integer; off = unset, `0`, `off`, `false`, `no`; anything else -- the empty string, whitespace before or after a value, trailing characters, an integer outside the range of `long` -- is not understood and refuses too, with `BEERS_ALLOW_MIP_LP='<value>' is not understood` in front of the refusal (the value echoed with control characters as `?` and cut after 32 characters, marked `...`) | Admits the internal `mip-lp` relaxation for development and tests (`KktReformulation::mip_lp_allowed`). Without an on-value the CLI refuses `-r mip-lp` with exit 1 before the instance load and the constructor throws. No `[env]` warning is printed |
| `BEERS_TEST_PADM_LANES_SEQUENTIAL` | `bilevel_padm_lanes` on, root PADM on | test hook: ctest `beers_deterministic_backend_highs` | no feature control | `1` = on, unset = off | Runs the two PADM twin lanes one after the other on the root pass's timeline, at any `-j`, with the budgets they have in parallel (until 2026-11-19 the sequential value of the lanes switch) |
| `BEERS_TEST_PADM_NODE_FREQ` | `bilevel_padm_node` on | test hook: ctest `beers_padm_work_*` (`check_node_padm_budget.py`) | no feature control | positive integer, unset = 50; anything else is a usage error | Node PADM every K-th evaluated open node instead of every 50th (until 2026-11-19 the frequency value of the node-PADM switch) |
| `BEERS_VERBOSE` | **`-V` transport** — `main` in `beers/app/RunBeers.cpp` does `setenv("BEERS_VERBOSE","1")` under `-V` and `unsetenv` otherwise | reached in **39 runs** (every run that passed `-V`); never set directly | print-only | `0`/`1`, default 0 (set by `-V`) | Gates the raw run banner, root-timing block, `Src:` legend and instance-structure diagnostics. Every read goes through `beers_env_on("BEERS_VERBOSE", false)` (fixed 2026-09-20; before, the MIP-side presence tests read `=0` as on) |
| `BEERS_LOAD_TIMING` | default path | never set in any of the 157 recorded runs | print-only, but it is the instrument that found the MPS-reader load front | `0`/`1`, **default 0** | Per-step `[load]` wall-time lines: aux parse / MPS parse / post-processing (`instance_loader.cpp`) |
| `BEERS_BRANCH_TRACE` | every complementarity branching decision | never set; `compl_branching_ab.sh` sets it | print-only | set/unset (presence-test) | One stderr `[btrace]` line per pair-branching decision (`HighsComplementarityBranching.cpp`; see `branching_policies.md`) |
| `BEERS_BNB_PLOT` | live log rows enabled (interactive terminal) | never set | print-only | `1`/`on` enables, **default off** | Live tree chart of dual and primal bound pinned above the log footer once the tree starts (`log_layout.cpp`) |
| `BEERS_DEBUGSOL_FILE` | **`HIGHS_DEBUGSOL` build** | not recorded — `runs.db` has no build-type column | **do not delete:** this is the fork binary's ONLY plumbing to the debug-solution machinery, i.e. the primary soundness instrument | file path | Supplies `mip_debug_solution_file` in `HIGHS_DEBUGSOL` builds (`HighsDebugSol.cpp`) |
| `BEERS_SDTEST_DEBUG` | `beers-test-sd-bound` binary (ctest) | **never** in `runs.db` — exercised by ctest only | test-only | set/unset | Per-sample primal/dual LP status + objective to stderr in `TestSdBound` (`beers/check/TestSdBound.cpp`). Omitted from the grouped `BEERS_SDTEST_*` row above |

## HiGHS options added by the fork

| option | default | meaning |
|---|---|---|
| `mip_min_free_memory` | `-1` (auto) | **Added 2026-10-18.** Live floor, in MB, on the memory still available to the process: `min(MemAvailable, cgroup headroom)`, cgroup v1 and v2 both read (`beers/util/HighsMemoryProbe.h`). When it falls below the floor AND this process holds at least 1 GB, `checkLimits` stops the MIP with `HighsModelStatus::kMemoryStop` (HiGHS status string `Memory limit reached`, bilevel exit code 7); the 1 GB gate makes the process that grew the one that stops. `-1` = `max(2048 MB, 3% of the total)`, `0` = off. Read at most once per 0.25 s of solve time; sub-MIPs are exempt. **Not deterministic**: the stop depends on what else runs on the machine, so benchmark runs that need reproducibility also pass `--memory-limit`. Born of `tree-25_3-3-3_002` (`--preset literature`, killed by signal 9 at 2934 s of a 3600 s limit; open-node storage grows ~15 MB/s) |
| `mip_max_tree_memory` | `inf` | **Added 2026-10-18.** Cap, in MB, on the estimated heap held by the open-node queue (`HighsNodeQueue::estimatedBytes()`: 72 B per stored domain change plus one `OpenNode` slot per node, calibrated with massif at ~2.4 KB per open node on that instance and ~6% above the measured resident size). Depends on queue contents only, so it is deterministic. Same stop status as above. CLI: `--memory-limit <GB>` Since the queue's chunk allocator was removed (2026-11) the estimate runs about 1.6x above the queue's resident size: a deterministic cap, conservative, not an RSS bound |
| `mip_complementarity_branching_point` | `""` | **Added 2026-10-23 (audit item 2).** Branching-point strategy of complementarity pair branching (`ComplementarityBranchingPointStrategy`, `beers/mip/HighsComplementarityBranching.h`): the point the candidates are built from before the policy (`mip_complementarity_branching_policy`) scores them. `node` = the node LP point (no auxiliary LP; every policy sees exactly its pre-strategy inputs), `face` = the face-canonical point at every pair-branching node outside heuristic dives (dual-side objective, λ-cleanup skipped while used), `auto` = decide once per solve between the two (the selector described under `BEERS_FACE_CANON_STATS`), or any strategy registered by the application (`ComplementarityBranchingPointRegistry`). Empty (default) = `auto`; the `literature` preset sets `node` (since 2026-11-20; earlier literature runs inherited `auto`). An unknown name warns at MIP set-up and resolves as empty. `-V`'s `[config]` line prints the resolved `point=`. ctest `beers_unit_compl_branching` (`compl-branching-point-*`) |

## Removed options

The retired experiment cleanup also removes the C++ interfaces
`core::Options::padm_ipm_init` / `padm_node_min_depth`,
`padm::Options::ipm_init`, `PadmReformulation::use_ipm_init`,
`BilevelGreedy::set_warm_point` /
`set_single_seed`, `KktReformulation::compute_slater_dual_bounds`, and
`CapacityBoundProvider` / `select_capacity_provider`. Callers should remove
these opt-in settings; PADM uses simplex initialization, node publications
have no global minimum-depth filter, greedy completion uses the supplied
leader seed, and static SD bounds use the reachability provider. User
heuristics retain their individual `node_min_depth` schedule.

| Removed | When | Why |
|---|---|---|
| Improvement-round localization of PADM (the trust-region box and the incumbent-pattern fixing, at the root and at nodes; and with them `PadmReformulation::set_trust_region` / `apply_incumbent_pattern`, `Options::local_improvement` / `trust_region_radius` / `recover_localization`) | 2026-08-10 | **Improvement-round localization: measured to add nothing.** The options' own docs had been asking for a full-set benchmark; it was finally run on 188 instances (95 mixed-integer + 69 interdiction + 24 assignment-interdiction), root node only (`mip_max_nodes=1`, `-t 120` so the root cap stays realistic), comparing the root-PADM objective against localization off on plain `origin/bilevel` (no restart ladder, so localization is the only variable). **Pattern (`2`) was byte-identical to plain on 188/188 -- every single instance.** Not approximately a no-op: literally one. Since an identical root point cannot change the tree, this also retires the old unsubstantiated "the localizations only pay off inside the B&B" claim. **Box (`1`) was net negative: 1 better against 15 worse** (172/188 identical), worst on interdiction (0 better / 8 worse). An earlier run of the same A/B *with* a restart ladder active credited the box with 4 wins; those were the ladder's own seed diversity, not the box -- removing the confound removed the wins. That is the expected outcome: in a KKT reformulation the complementarity pattern *is* the decision, so fixing the decisive pairs leaves only near-degenerate slack to search, and restricting the neighbourhood while simultaneously demanding a strictly better objective pushes on the very reason an improvement round already struggles to move. The recovery machinery (expand x10 twice, then drop) was the tell. Removing them also makes the eps-optimality certificate unconditional -- nothing can shrink the 1st model any more, so its feasible set is the HPR plus the objective cut by construction -- and frees the portfolio's fourth worker slot for the seed axis, the one measured to relocate the search |
| The background side-probe, with its streaming, ordering and refresh settings and its slot and wait in the asynchronous tree, and bits 3/4 of the then root-probe mode mask (mid-search serial passes / mid-search row pins) | 2026-09-29 | **All in-tree probing measured neutral.** The side-probe re-swept the root probe on its own thread after every incumbent improvement. `back-probe-300` (434, -j4): 354 = 354; `pwork-j4-esp-bgprobe` (espresso, -j4): 140 = 140, sgeo s10 4.80 vs 4.75; on the time-limit instances final gaps and dual bounds moved within single-seed noise (nw04-0.1 +3.7 pp in one run, -6.5 pp in the other). Both runs gave the probe a core BEYOND `-j`, so they bound its value from above. Bits 3/4 "no longer hurt but still do not pay" (2026-07-05 sweep, identical solved sets). It was also the only raw thread outside the `-j` budget. Standard MIP solvers re-probe through restarts, not in the tree -- that is the route to revisit, not this |
| Pair-aware Feasibility Jump (root run, bus lane, node bursts, FJ/PADM ladder), the per-pair PADM weights fed by FJ and their cap, the parallel PADM portfolio, and the `-j >= 2` greedy side lanes (greedy first or in parallel, with their PADM budget multiplier and minimum seconds) | 2026-09-29 | **FJ generated only sigma patterns adjacent to its seed** (it walked continuous KKT coordinates, the 1-opt-barren neighbourhood): no incumbent that mattered changed on 22 instances x 3 arms at `-j 2`, its two wins duplicated CLNS 30-100x slower; the portfolio was never benchmarked at `-j >= 2`, and a perfect root incumbent is worth +0 solved / ~2% wall. Decision record: `heuristics.md`, "FJ and the PADM portfolio removed 2026-09-29" |
| Incremental basic-value update and perturbed-dual reuse/update across warm re-solves ( their `HighsEkkWorkCounters` and the persistence-check relative-tolerance lane) | 2026-10-16 | **Measured inert / neutral, removed.** set50 (50 curated-espresso instances, 120 s, `-j 1`, seeds 1-3, seed-paired against a same-binary control on the #20 stack `e394cf995f`; campaign `highs-bilevel-evaluation/scratchpad/stack-eval-20261016/` (REPORT.md, an-set50-seeds.txt; motherbase `results/se16-s50-*`, unfinalized)): the perturbed-dual reuse pooled time ratio 1.001 (per seed 1.003/1.000/1.000), **40/40 identical trees on every seed**, time-limit node rate 0.988-0.991; on top of the tree-only freeze guard (next row) also 1.001 and 40/40 identical. It only fires while random vectors stay frozen and then saves a perturbed `computeDual()` that the stack's row-wise PRICE already made cheap. The incremental basic-value update pooled 0.997 (0.973/1.011/1.007), changes about half the trees (21-22 of 40 identical), solved set unchanged; its time-limit node-rate gain (pooled 1.037) comes from drayage alone, which drifts run to run under wall-budget heuristics. Neither beats set-level seed noise (~5%). Trace slots are retained as reserved (`unset`/zero) so V8-V10 captures stay readable; see [measured negatives](measured_negatives.md#node-lp-matrix-bookkeeping) |
| The tree-only frozen-randvec guard (sample the frozen-randvec guard of the main MIP's resident relaxation on warm tree node solves only and switch that solver's HEkk backstop guard off; `HighsLpRelaxation::freezeGuardTreeOnly`/`useTreeOnlyFreezeGuard`, `HEkk`/`Highs`/`HighsLpBackend::setFrozenRandvecGuardExternal`) | 2026-10-17 | **Measured within noise, removed; never default.** It changed tie-breaking. set50 (2026-10-16, 50 curated-espresso instances, 120 s, `-j 1`, seeds 1-3, seed-paired against a same-binary control; `highs-bilevel-evaluation/scratchpad/stack-eval-20261016/REPORT.md`): solved time 1.001, pooled time-limit node rate 1.078 driven by ic97 (+15-23% every seed) while neos-950242 was 5-16% slower on every seed. tl43 (2026-10-16, 40 stratified time-limit instances with a tree plus 3 set50 time-limit ones, 120 s, seeds 1-3; `scratchpad/followup-20261016/REPORT.md`, PR #26): time-limit node rate 1.019 (per seed 1.075 / 0.994 / 0.990), 1.009 with an early-trip fix for neos-950242's late latch, no newly solved instance; gains only where the tree stays frozen (ic97 1.18, cap6000 1.10). The default frozen-randvec feature and its guards (`HighsLpBackend::sampleNodeResolveIterations` on `resolveLp` re-solves, the `HEkk::returnFromSolve` backstop and its off switch) were unchanged by the removal. The node-LP trace keeps its V8 slot as reserved (`unset`); replay reports an older capture's value as retired and ignores it; see [measured negatives](measured_negatives.md#node-lp-matrix-bookkeeping) |
| The `count` and `lookahead` rule trials and their difference trace (the face-canonical selector study's rule trials on the default tree: `HighsSearch::faceRuleTrial`, `HighsLpRelaxation::lookaheadBegin`/`lookaheadChild` and their private raw `Highs` copy) | 2026-10-23 | **Rejected as selectors in the face-canonical selector study (2026-10-21), removed with the move to the branching-point strategy.** `count` compared the violated pairs of the canonical point and the vertex on default-rule nodes; `lookahead` solved both picks' children on a raw `Highs` copy of the node LP and scored the capped child-bound gains, and that study measured that score ANTI-correlated with tree size on interKP (the face picks score higher and grow the tree 7x). The face-tree trial, then the default trial rule, was kept (it went on 2026-11-12, row below) |
| Value-function / dual-Benders root cuts | pre-2026-07 (implemented and measured in `0f04c7f`, then removed) | **The cut family NEVER fires**: at every HPR optimum `dl'y < phi(x)` -- conflicting-objective bilevel relaxations cheat on the CONCAVE side of the value function, which linear (x,y)-cuts cannot validly express; that nonconvexity is what complementarity branching enumerates. **Do not re-propose** |
| The face strategy's opt-in paths: the face-tree trial with its trial ratio of the `auto` mode, node count, ratio and diagnostics; the forced face objectives (modes 1/2/3) with their no-cleanup variant (the only producers of the unranked cleanup, `HighsComplBranchPoint::Cleanup::kRunUnranked`, removed with them); the `auto` selector's probe, minimum candidates, minimum density and ratio settings; the face LP's maximum depth, work share, salt, epsilon, dual tolerance and rebuild settings; and the face start switch of the PR #49 engine | 2026-11-12 | **Dead opt-in paths of the face strategy; the measured setting is the constant.** The `auto` selector was measured as one rule (30 violated pairs, 2 coupled rows, ratio 1.05; without the last two, the first version, interKP was 1.85x slower) and the face objective as one setting (dual side, eps 1e-3, dual tolerance 1e-7, salt 0); the trial, the forced modes and the gates had no default-path measurement after the strategy became the default. Always warm-starting from the previous face basis was the only non-default value of the face start switch, which was named after the PR #49 engine. The node point is selected by the HiGHS option `mip_complementarity_branching_point=node` (its environment duplicate went 2026-11-19) |
| The dense-cut rule's budget, length fraction and minimum length | 2026-11-12 | **Fixed as constants: the root rule refuses every intersection cut longer than max(0.3 x columns, 200) entries.** The 2026-10-20 report on dense cut rows: fires on 137 of 326 espresso+lungo instances; at `-t 60`, both node-LP solvers, solved 119 = 119, shifted geomean 0.924 (PR #49 engine node LPs) / 0.906 (native), interKP-500-100-2-2 / 4-2 / 3-1 B&B 0.11-0.35x; budgets 1 and 2 x the model rows' entries (4-9 dense cuts on interKP) kept most of the node increase, and the length knobs were never moved. The globally valid companions of node cuts are built only off the root, so they are outside the rule. ctest `beers_policy_gate_dense` requires refusals on bmilplib_410_8 |
| The native cleanup LP's dual cost perturbation multiplier and random seed | 2026-11-12 | **Diagnostics of the 2026-10-20 air04 / ic97 node-count study, never for production.** They set the native cleanup LP's dual cost perturbation multiplier / random seed: unperturbed native cleanup gave air04 1630-1657 median nodes against 298-391 perturbed, seeds 1-3 gave 339-365. The candidate weight (`BEERS_LAMBDA_CLEANUP_NONCAND_W`) is what removed that dependence |
| The λ-probe survivor skip's modes 0-2, its maximum age and minimum deep work, and the deep-probing work share | 2026-11-12 | **Fixed as constants:** survivor skip mode 3 with age 250 and mean deep work 128 (the only measured setting, report of 2026-10-22 on the λ-probe pass and lanes), deep share 0.1 (owner decision 2026-11-12; see *Lambda-side node probing*) |
| The off arms of the propagation row pre-test's relative clause, of its one-infinity pre-test, of the one-scan propagation of two-sided rows, and of the pair values the λ-cleanup shares with branching (`lambdaCleanupSharePairValues`) | 2026-11-12 | **Accepted levers, kill switches retired.** All four are trajectory-identical by construction and were carried by the campaigns from e04411b34 and 945089d74 onward. Reports of 2026-10-24 (B&B outside the node LP) and 2026-10-25 (the probe's row propagation on OR): shadow 0 mismatches in 1.12G tests (relative clause) and on 6 instances (one-infinity pre-test), probe time OR 0.85-0.99. Report of 2026-10-22 (pair values shared with branching): ic97 B&B 15.05 -> 14.59 s, identical trees; its off arm was exercised by no test. The shadows (`BEERS_PROP_ROW_SKIP_SHADOW`, `BEERS_PROP_FUSED_CAPACITY_SHADOW`) stay and still check the one-scan path against the per-side scans |
| Warm-started greedy follower LP | 2026-11 (#50) | **NEGATIVE:** warm-starting the greedy follower LP: ex9_0_100 greedy-root 22.90 s cold vs 44.98 s warm, and 61.41 s with nothing found once combined with first-solve presolve |
| The all-lower-bound corner as the first greedy seed and as the completion seed | 2026-11 (#50) | **INERT / wrong premise:** the all-lb corner first was inert on supportcase6 / eilA101-2 / tbfp-network; the corner is a sweep seed, not a completion seed. Details: [measured_negatives.md](measured_negatives.md), "Greedy completion seeds" |
| An unceilinged heuristic pool | 2026-11 (#50) | **NEGATIVE:** an unceilinged heuristic pool ran about 570 s and 625 s of heuristics on `-t 300` solves without the wall clamp |
| The rounding polish (`round-cand`) on every node | 2026-11 (#50) | **NEGATIVE:** `round-cand` on every node was accepted on 0 of 19 instances |
| Slater dual bounds, with their LP-computed alpha | 2026-11 (#50) | **NEGATIVE:** geomean 1.275, 64 slower / 0 faster, plus 29 setup SIGKILLs; within it, the LP alpha cost about 580x the `box` alpha time at identical coverage on general20. See [measured_negatives.md](measured_negatives.md) |
| IPM initialisation of PADM | 2026-11 (#50) | **NEGATIVE:** IPM initialisation of PADM benchmarked uniformly slower than cold primal simplex ([measured_negatives.md](measured_negatives.md)) |
| The node-PADM minimum depth (a minimum-depth filter on node user-solution publications) | 2026-11 (#50) | **NEGATIVE:** the node-PADM depth gate was within noise and lost 2 time-limit-edge solves |
| The off switches of the λ-cleanup backoff, of its uniform weights (the `gap` weighting) and of its changed-entries update lane; of the propagation row pre-test and the fused capacity threshold; of the λ-probe's dual-side pre-filter; and the face-canon cold re-solve check | 2026-11-14 | **Their on behaviour is the only behaviour.** None of the off arms was exercised by a campaign after it became the default; the pre-test and fused threshold were trajectory-identical by construction (shadow 0 mismatches, kept as `BEERS_PROP_ROW_SKIP_SHADOW` / `BEERS_PROP_FUSED_CAPACITY_SHADOW`), as was the pre-filter; uniform weights beat `gap` over 434 instances under both ranks; the backoff is part of the #53 policy bundle (its bisect and review, 2026-11-10). The face check was a print-only cold re-solve of every face LP |
| Node re-fires of the rounding polish, with their time cap | 2026-11 (#50) | **Retired** in the 2026-07-30 node-heuristic sweep (node re-fires of the rounding polish) |

## `BEERS_PADM_*` environment variables (`beers/padm/`)

| Variable | Gate | Exercised? | Verdict | Values | Meaning |
|---|---|---|---|---|---|
| `BEERS_PADM_DUAL_RESOLVE` | PADM sub-solves run (`-P` != `off`, i.e. the default) | never set in any of the 157 recorded runs | no measurement recorded | `0`/`1`, default 0 | `1` keeps the HiGHS default simplex strategy for the warm re-solves; by default they run primal simplex from the warm basis |
| `BEERS_PADM_SOLVER_LOG` | PADM sub-solves run | never set in any of the 157 recorded runs | print-only | `0`/`1`, default 0 | Enable solver logging in the PADM sub-solves. **Since 2026-09-14 this is the ONLY route to it** -- `-V` no longer forwards verbosity to the PADM blocks. Applied in `build_models()`, after `configure_models()` has set the flag off, so it still overrides. Expect a full HiGHS banner per ADM iteration per block: ~60 banners on a 20 s 2AP05-13 run, tens of thousands on a 600 s run with node-level PADM. Not on the root PADM lanes (`bilevel_padm_lanes`): a lane instance is quiet (`PadmReformulation::set_quiet`), skips the `[padm-debug]` dump and keeps both models' output off, since it runs off the MIP thread and must not write `std::cout` |
| `BEERS_PADM_SUBSOLVE_TRACE` | PADM LP block solves | T1 2026-10-19 | print-only | set/unset | One stderr `[padm-sub]` line per LP block solve: block size, status, iterations, wall, update and build (already / 64) ticks, raw scan entries (PRICE/CHUZC/CHUZR), raw LP presolve and postsolve units and the charged work update + build + 0.25 x scan + 26 x presolve + 0.73 x postsolve (the measure `synthetic_ticks()` and the clamp use; the pricing floor dropped in the PR #53 policy bisect is gone) |

## Appendix A -- parsing traps (reported 2026-09-10; most fixed 2026-09-20)

`beers/data/env_flag.hpp` exists precisely to prevent these.  The
2026-09-20 pass added `beers_env_double` to the shared
parser and routed the behaviour-relevant traps through it; entries below are
annotated FIXED or LEFT accordingly.  The remaining presence-tested knobs are
print-only, where the `X=0`-enables trap is harmless.

**Presence-tested, so `X=0` still ENABLES the feature** -- 26 knobs, all
diagnostics: `BEERS_BNB_TRACE`, `BEERS_BRANCH_TRACE`, `BEERS_C1D_ABSORB_STATS`,
`BEERS_CANDSTAT`, `BEERS_COMPL_ROWDIRTY_CHECK`, `BEERS_COUPLING_STATS`,
`BEERS_CUT_DIAG`, `BEERS_DEBUG_PRESCAN`, `BEERS_DEPTHSTAT`, `BEERS_FACE_CANON_STATS`,
`BEERS_FLOORSTAT`, `BEERS_LAMBDA_CLEANUP_DIAG`, `BEERS_LAMBDA_CLEANUP_STATS`,
`BEERS_NODE_PROFILE`, `BEERS_NODE_STACK_STATS`, `BEERS_PADM_SUBSOLVE_TRACE`,
`BEERS_PRC_STATS`, `BEERS_PRESOLVE_TIMING`, `BEERS_PROBE_TRACE`,
`BEERS_PROBING_TRACE`, `BEERS_SD_CAPBOUND_DEBUG`, `BEERS_SEP_TRACE`,
`BEERS_COMPL_ANALYTICS`, `BEERS_COMPL_FBBT_LOG`, `BEERS_COMPL_GLOBAL_STATS`,
`BEERS_COMPL_PROP_VERBOSE` (checked against the code 2026-11-19).

All of them are print-only, so the trap is harmless there.
`BEERS_DBGSOL_LPSCAN`, `BEERS_SD_ROOT_AGG_DEBUG` and `BEERS_VERBOSE` left this
list on 2026-09-20 (shared word parser; `BEERS_DBGSOL_LPSCAN` is also latched
into a static, it used to pay a `getenv` per node).

**Knobs read by two incompatible parsers:**

* `BEERS_VERBOSE` -- FIXED 2026-09-20: all three MIP-side presence tests now go
  through `beers_env_on("BEERS_VERBOSE", false)`, matching `instance_data.h`.
  (Was latent only because the app writes `"1"` under `-V` and `unsetenv`s
  otherwise.)
* `BEERS_SD_ROOT_AGG_DEBUG` -- FIXED 2026-09-20: one `envFrac` read decides
  (`=0`/off silent, `>=2` full row dump), and the two presence tests in
  `HighsMipSolverData.cpp` are `beers_env_on`.

**Unvalidated numeric parses:** the four reported here were fixed
2026-09-20 or have since become constants.  On 2026-11-19 the numeric
parameters that remain as diagnostics or test hooks moved from raw
`atof` / `atoi` (every word, `off` included, read as 0) to the strict
`beers_env_number` / `beers_env_integer` (`env_flag.hpp`: a plain number, for
the integer knobs a plain decimal integer, is taken as given and reads as
before; anything else warns and keeps the default, where the old reads
took the leading number or 0 -- so a word such as `off`, an empty value
and, for an integer knob, `1e3` or `2.5` now mean the default): `BEERS_HEUR_POOL_FRAC`
(where `off` used to select the legacy pool), `BEERS_NODE_HEUR_START`
(where `on` started node heuristics at once), `BEERS_PADM_PROBE`,
`BEERS_LAMBDA_CLEANUP_NONCAND_W`, `BEERS_LAMBDA_CLEANUP_PV_CHECK`,
`BEERS_BRANCH_LEVERAGE_FRAC`, `BEERS_CUTUSE_WINDOW`, `BEERS_CUTUSE_MINFRAC`,
`BEERS_SD_CAPBOUND_MUT`, `BEERS_COMPL_FBBT_ROUNDS`, `BEERS_FACE_CANON_ITERS`;
`BEERS_NODE_STACK_CHECK` uses the shared word parser (`off` used to enable
it).  `BEERS_TICKS_PER_SEC` keeps `atof`: a non-number reads as 0, which the
solver refuses with an error.  (The greedy pricing count's
"on-word reads as 0" trap resolved differently: the pricing machinery
itself was deleted with the greedy sweep on the trunk.)
**Other reporting defects:**

* FIXED 2026-09-20: `BEERS_DBGSOL_LPSCAN` is latched into a `static` (it used
  to re-read the environment on every node containing the reference point).
* `reportRunBanner()` writes to raw `std::cout`, bypassing `log_options` /
  `output_flag` (`HighsMipSolver.cpp`).

## Appendix B -- in-code comments this file now contradicts

Each of these was checked against the code and the benchmark record on
2026-09-10.  **The doc is the winner in every case below**; the comments are
stale, not wrong-at-the-time.

| site | says | why it is stale |
|---|---|---|
| `HighsMipSolverData::rootSeparationLoopStep` | the bound-stall SCOPE paragraph: "Measured on the curated 434 at defaults no instance even reaches 6 rounds, so this gate changes nothing there today" | true when it was written, because the default was then `-C node` (root separation off).  **`-C root` became the default on 2026-09-09** and the same comment's own preceding paragraph records xuLarge running 34-60 frozen rounds under `-C root`.  `boundstall2-rootcap30-300` then measured `k=5` at 13-15% faster with zero status flips and the xuLarge family tax 1.495 -> 0.965, and `boundstall-k1-300` showed `k=1` structurally losing lotsize.  The gate is load-bearing on today's default |
| `presolve_paper_analysis.md` (four places) | a separate solution verification (once an environment switch) is the presolve regression check | that verification was deleted 2026-07-22; the check is the native `compl. viol.` line in the Solution status block |

## Appendix C -- what could not be established

1. ~~**Root-probe mode bit 0 -- code bug or doc bug?**~~  **RESOLVED
   2026-09-17 by `3621f0ec8`**: the missing guard was the code bug, and bit 0
   then gated the column-pair loop (`HighsMipSolverData.cpp` -- the `mode & 1`
   tests around the column loop and its two entry points).  Since 2026-11-19
   the probe is one switch, `bilevel_root_probing`, and the mode tests are
   deleted.  The finding as
   originally written -- "there is no `mode & 1` test anywhere in the tree" --
   was correct when audited on 2026-09-10 and is obsolete now.  Historical
   probe sweeps run before that commit should still be read as having run
   full column-pair probing regardless of bit 0.
2. **`BEERS_CUTUSE_WINDOW` / `_MINFRAC` reachability.**  The detector genuinely
   runs on the default path (`HighsSeparation::separationRound` needs only `compl_mode &&
   num_nodes != 0 && scaledOptimal`; node separation ROUNDS still happen under
   `-C root` because they are gated by `mip_allow_cut_separation_at_nodes`, not
   by the cut mode), so `cutuse_phase_` can latch.  Both of its consumers are
   inert at the default -- one kills node cut generation, already off; the other
   shortens the plunge limit only at `max_num_workers > 1`.  It could not be
   ruled out **by reading** that a sub-MIP or restart path re-reads the phase.
3. **DEBUGSOL-gated knobs.**  `runs.db` records no build type, so `BEERS_DEBUGSOL_FILE`
   and `BEERS_DBGSOL_LPSCAN` are marked "not recorded", never "never exercised".
4. **Three sweeps ran but their conclusions were never written down.**
   `candmult-sweep` (node-cut candidates built for 2/4/8 times the cut
   limit), `candsel-sweep` (a node-cut limit of 5 and a cut parallelism
   threshold of 0.7) and the `gaudit-*` arms all carry empty `notes`.  The
   runs exist and the per-instance results are on disk, so the verdicts for
   those three settings are recoverable but are not on record today.  The
   candidate multiple and the parallelism threshold are constants now
   (`kCandidateMult` = 1, `kMaxParallelism` = 0.9 in
   `HighsComplementarityCuts.cpp`).

---

# Migrated from source comments (2026-08-14)

# Staged: solver options / banner history (from source comments)

## Banner must reproduce solve() precedence (from solver.h, print_config_banner())

(HISTORICAL, fully resolved 2026-09: `HighsSdProjectedCuts` was deleted,
then the -X branch that fed it, so there is only one branch left and no
precedence to reproduce.)  -R and the lazy SD separator were MUTUALLY
EXCLUSIVE branches in solve(): with -R no SD template is installed, so
HighsSdProjectedCuts (all three slicing channels and the OBBT refiner)
never fired -- verified by a -R run emitting zero sd-proj/sd-remap lines.
The banner used to read the lazy-SD environment switch alone and printed "Strong duality on
(root: off, node: on)" on every -R run, which is simply false: it is the env
state, not what runs. The banner is printed before the branch is chosen, so
it cannot observe the outcome -- it had to reproduce the same precedence
itself.  (`SdPrecedence`, the one-field carrier of that lesson, and
`Options::add_initial_vis` are deleted: with no option left, the banner
prints the one mechanism unconditionally.)

## -t budget semantics change (from solver.h, run_native_bnb())

-t bounds TOTAL wall clock: the B&B gets whatever preparation left over.
Before 2026-08 the full -t went to the B&B and prep time came on top, so
time-limited runs overshot by the prep cost.

## -R default flip (from beers/app/RunBeers.cpp, option defaults)

The static SD block (-R) is the DEFAULT since 2026-08-08: measured +5
solved and ~1.3x faster than the lazy separator over 434 curated instances
at 300s. -R was later kept as an accepted no-op, and is now REJECTED as an
invalid option (removed with -X).  Since 2026-09 the block is UNCONDITIONAL: --no-initial-vis (-X) opted back out to the lazy
path, and that path is deleted.
