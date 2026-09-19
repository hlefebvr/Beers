# Environment-knob audit (2026-09-10)

Classification of `HBS_*` / `HIGHS_*` environment knobs read by the fork.

**SNAPSHOT, NOT A LIVE INDEX (stamped 2026-09-19).** This file was complete when
written and has since only been PRUNED as knobs were deleted; it has never been
extended. It is missing every knob added by the root-heuristic work --
`HBS_HEUR_POOL_FRAC`, `HBS_HEUR_ALL`, `HBS_HEUR_ATTR`, `HBS_HEUR_SKIP_GAP`,
`HBS_HEUR_WALL_CLAMP`, `HBS_HEUR_WALL_STOP`, `HBS_HEUR_ROUND_BUDGETED`,
`HBS_ROUND_CAND_GREEDY_ONLY`, `HBS_ROUND2_DIFF`, `HBS_FC_HPR_SEED`,
`HBS_GREEDY_*` and others. **`solver_options.md` is the live index; use that.**
The value here is the PARSER-CONVENTION analysis (raw `atoi`/`atof` traps,
divergent parsers for one knob), which is what it was written for.
**This audit proposes no deletions of its own.** It classifies rather than prunes; the owner decides
what goes.

## Classes

| class | meaning |
|---|---|
| `live-default` | Read on the default path of an ordinary run and changes behaviour there. Deleting it changes results. Includes default-ON knobs whose `=0` arm turns a default-path feature off, and numeric knobs whose default value feeds a live formula. |
| `live-diagnostic` | Reachable and useful, but only produces output (stats / trace / dumps) or gates an off-by-default experiment or ablation. Deleting it loses a tool, not a result. |
| `dead` | The code it gated is gone, or it is read but can no longer affect anything. Deletion candidate. |
| `unreachable` | Read at a site that cannot execute (guarded by something always false, or in a function with no live caller). Deletion candidate. |

`doc?` = does `highs/bilevel/docs/solver_options.md` carry a row for this exact name.

## Reference configuration

The "default path" means: `highs_bilevel_solver -i <inst> -t <secs>` with no other flag.
That is `-r lp-lp`, `-b max-product`, `-j 1`, `-C root` (root separation on, node
separation off), `-P improve`, `-Q 0`, no `-V`, and the SD root-aggregated block ON
unconditionally (`-R` was deleted 2026-09-10 as an accepted no-op).

Knobs reachable only under `-r mip-lp`, `-C node`/`both`, `-j >= 2`, `-P off`, a
`HIGHS_DEBUGSOL` build, or another knob's non-default arm are **not** dead — they are
`live-diagnostic` when their consumer still exists.

## Inventory

185 knobs were audited (153 `HBS_*`, 32 `HIGHS_*`). A full `getenv`/`hbs_env_*` sweep of
the tree found exactly eight further env names, listed in the appendix: five test-only
`HBS_SDTEST_*` probes in `check/bilevel/TestSdBound.cpp` and three `PADM_*` knobs in
`highs/bilevel/padm/`. (`HIGHS_VERSION_MAJOR/MINOR/PATCH` also match the name pattern but
are pybind11 attribute strings in `highspy/highs_bindings.cpp`, not environment variables.)

## Result

| class | count |
|---|---|
| `live-default` | 85 |
| `live-diagnostic` | 100 |
| `dead` | **0** |
| `unreachable` | **0** |
| total | 185 |

Documentation: 94 of the 185 have a `solver_options.md` row (2 of them share a grouped
row, 1 is stale — see below); **91 are undocumented**.

Confidence: 179 `high`, 6 `med`, 0 `low`.

**No knob in the tree qualified as `dead` or `unreachable`.** That is the headline, and it
contradicts the earlier estimate of ~148 deletion candidates. That estimate came from
counting knobs "read at ≤1 site", which is the NORMAL pattern here — every one of these
knobs is read once into a function-local `static` or a member and then consumed elsewhere,
usually several times. Reading a knob once is how this codebase is written, not evidence
that nothing consumes it. Every knob in this audit was traced from its read to a live
consumer.

The reason the tree is this clean is visible in `solver_options.md` itself: the file
carries 37 `**DELETED**` tombstones. Knobs whose experiments went negative have already
been removed together with their code, repeatedly and recently (the 2026-09 sweep alone
retired the lazy-SD stack, the product-triple stack, the separation models and the OBBT
sweep). This audit found the residue of that discipline, not a backlog.

### What `live-diagnostic` is carrying

The 100 `live-diagnostic` knobs are not one population. Roughly:

- **~40 print-only instruments** (`HBS_*_DEBUG`, `*_STATS`, `*_DIAG`, `*_TRACE`,
  `HBS_NODE_PROFILE`, `HBS_PRESOLVE_TIMING`, `HBS_PRC_STATS`, the `WRITE_*` dumps).
  Deleting any of these loses a tool. `HBS_DEBUGSOL_FILE` and `HIGHS_COMPL_CUT_CHECK_SOL`
  are soundness instruments and should be treated as load-bearing despite being off by
  default — `HBS_DEBUGSOL_FILE` is the fork binary's ONLY plumbing to the debug-solution
  machinery.
- **~35 knobs live only in a non-default but supported configuration** — chiefly the 25 cut
  knobs that need `-C node`/`-C both`, and the parallel-tree / background-probe knobs that
  need `-j >= 2` (some additionally `HBS_HIGHS_OPTS="parallel=on"`).
- **~25 off-by-default ablations and A/B switches** (`HBS_CCUT_NO_BTRAN_REUSE`,
  `HIGHS_MIP_LP_NO_SCALING`, `HBS_NODE_NO_PERTURB`, `HBS_FREEZE_NOGUARD`, the Slater
  family, the FJ family, `HIGHS_COMPL_PROBE_PAR`, `HBS_SD_CAPBOUND`, …).

### Two structural facts that decide most classifications

1. **`-C root` is the default since 2026-09-09.** Root separation runs; node separation
   does not. Of the 30 complementarity-cut knobs, only five touch the root pass
   (`HIGHS_COMPL_DYN`, `HIGHS_COMPL_TILT`, `HIGHS_COMPL_TILT_L`, `HBS_CUT_TILT_BESTOF`,
   `HBS_CUT_ROOT_LIMIT`). The other 25 sit behind `!atRoot`
   (`HighsComplementarityCuts.cpp:2357`). They are reachable and real under `-C node` /
   `-C both`, which is why none is `dead` — but on the shipped default they cannot change
   a result.
2. **`HBS_FJ` is default 0** (since 2026-07-30, measured dry or negative). Twelve FJ /
   PADM-weight sub-knobs sit behind it, and six of those are TRIPLE-gated (`HBS_FJ=1` +
   `-j>=2` + `HBS_FJ_PAR=0`), because `fj_padm_ladder` has exactly one caller, on the
   `!fj_par` branch: `HBS_FJ_BURST`, `_BURST_SECS`, `_BURST_MAX`, `_BURST_FRAC`,
   `HBS_PADM_PW`, `HBS_PADM_PW_CAP`.

A third fact cuts the other way and is worth recording because it is the trap this audit
was warned about: under `-r mip-lp` the leader keeps its integrality
(`relax_all_vars`, `kkt_reformulation.hpp:2606`, starts at `ul_num_primal_vars` instead of
0), which makes generic HiGHS MIP machinery reachable. For the heuristics layer, though,
mip-lp *reduces* reachability rather than adding it: `kkt_reformulation.hpp:1478-1488`
disables greedy, rounding and root PADM outright under mip-lp. No knob's classification
here rests on mip-lp being unreachable.

### Knobs I could not classify with full confidence (6)

All six are live either way; the uncertainty is `live-default` vs `live-diagnostic`, never
live vs dead.

| knob | open question |
|---|---|
| `HBS_SEP_BOUND_STALL_K` | The in-code comment (`HighsMipSolverData.cpp:4753-4755`) says "measured on the curated 434 at defaults no instance even reaches 6 rounds, so this gate changes nothing there today", but `solver_options.md:99` records k=5 collapsing xuLarge from 34–60 rounds to 5 under `-C root` (family tax 1.50 → 0.965). Both cannot be true of the same configuration. One measurement settles it; if the doc is right this is squarely `live-default`. |
| `HBS_CUTUSE_WINDOW` / `HBS_CUTUSE_MINFRAC` | The detector genuinely runs by default (node separation ROUNDS still happen under `-C root` — they are gated by `mip_allow_cut_separation_at_nodes`, not by the cut mode), so `cutuse_phase_` can latch. But both consumers are inert by default: one kills node cut generation (already off), the other shortens the plunge limit only when `max_num_workers > 1`. Could not rule out by reading that a sub-MIP or restart path re-reads the phase. |
| `HBS_USERSOL_REPAIR_ITERS` | Tunes a live default-ON feature, but its own default is the sentinel `-1`, so at default the `max(10000, 20·n)` formula decides and the knob contributes nothing. |
| `HIGHS_USERSOL_MIN_DEPTH` / `HBS_PADM_NODE_DEPTH` | Same shape: the depth gate is never installed at the default (`kkt_reformulation.hpp:1542` requires `> 0`), so the knob is inert until someone sets it — but when set it changes the tree, not just output. |

The general rule applied: a knob whose default value IS the live constant
(`HIGHS_COMPL_PROP_DYN` = 1e8, `HBS_SD_ONEFACET_MIN_NNZ` = 10000, `HBS_CUT_ROOT_LIMIT` = 30)
is `live-default`; a knob whose default means "do not override another authority"
(`HBS_NODE_EDGEWT`, `HBS_DSE_CARRY`, `HIGHS_MIP_LP_NO_SCALING`) is `live-diagnostic`.

## Findings for the owner

### A. A documented ablation bit does nothing (substantive)

`solver_options.md:180` documents `HIGHS_COMPL_PROBE` bit 0 as "column-pair decisions".
**There is no `mode & 1` test anywhere in the tree.** The only low-bit test is `!(mode & 3)`
(`HighsMipSolverData.cpp:1132` and `:2154`), which gates the WHOLE pass on EITHER bit; the
column-pair loop at `:1631` has no guard and `order` is built unconditionally by
`complementarityProbeOrder()`. Verified by exhaustive grep — the only bit tests present are
`& 2`, `& 3`, `& 4`, `& 8`, `& 16`.

Consequence: `HIGHS_COMPL_PROBE=2` ("row pins only") silently still runs full column-pair
probing. Any past A/B that used bit 0 to isolate column-pair probing measured something
else. Either the guard is missing or the doc is wrong; both are cheap to fix, but the
choice changes how the historical sweep results should be read.

### B. `HBS_PLUNGE=0` means plunge length 1, not "off"

`HighsMipSolver.cpp:1455-1457`: a presence-test plus `max(1, atoi(...))`. `HBS_PLUNGE=0`
therefore sets a plunge length of **1** on the plain serial default path — which reads as
"disabled" but is an aggressive best-first search. This is the only behaviour-changing
presence-test knob in the tree.

### C. Two stale `solver_options.md` rows with no `DELETED` marker

`HBS_VERIFY` (`:65`) and `HBS_BENCH_SNAP` (`:144`) are documented as live; neither the knob
nor its consumer exists anywhere in the tree (details in Appendix B). Every other
documented name without a read site already carries an explicit `**DELETED**` / `REMOVED`
marker, so the convention is otherwise being kept faithfully. `HBS_VERIFY` matters more
than a stale row usually would: `presolve_paper_analysis.md:576/598` still names it as the
regression check for the presolve work, so either the row needs a tombstone or the
instrument needs restoring.

### D. Descriptions that no longer match the code

| knob | mismatch |
|---|---|
| `HBS_BNB_TRACE` | Doc says "node-by-node B&B trace". The code has no trace — all three uses (`HighsSearch.cpp:2050/2202/2371`) print one anomaly warning when a branching flip lands on a continuous column. It is an integrality-flip assertion channel. |
| `HIGHS_COMPL_PROBE` bit 1 | Doc says row-pin decisions are "applied only while the tree is empty". `HighsMipSolverData.cpp:1710-1711` also allows them whenever `force_row_pins` is set, which the background side-probe sets unconditionally (`:1862`). |
| `HIGHS_COMPL_BPC` | The row reads as if the knob is live on the default path. `emitBoundProductCuts` returns unconditionally at the root (`:858`) and node cuts are off by default, so it cannot change anything without `-C node`/`-C both`. |
| `HBS_SLATER_ALPHA` | Doc calls it a "box fallback value" (a float). The code only tests `== "box"` (`kkt_reformulation.hpp:1971`) to switch alpha from exact LPs to interval arithmetic. |
| `HBS_SLATER_EXISTS` | Doc says "assume a Slater point exists (skip the existence check)". It actually enables structure-specific interdiction "exists"-bounds, and additionally requires `HBS_SLATER=apply` or `row`. |
| `HBS_STRATCUTS` | Doc points at `incl/highs_bilevel/strategy_cuts.hpp`, a pre-internalization path. The file is now `highs/bilevel/core/strategy_cuts.hpp`. Same stale path in `paper_roadmap.md:293` and `todo.md:295`. The knob itself is fully live and default-on. |
| `HBS_R_COMPL_OES` | The row still describes `-R` as a flag; `-R` was deleted 2026-09-10 and the block is unconditional. The mechanism description is right, only the framing is stale. |
| `HBS_SEEDED_CUTS_LOG` | Also gates the `[sd-veto]` duplicate-column-merge veto reasons (`HPresolve.cpp:10456`ff), which the doc does not mention. |
| `HBS_NODE_PROFILE` | Doc describes only the FBBT-vs-node-LP split; the instrument now spans 12 sites with driver-loop, in-eval, HEkk wrapper/solve/rebuild/iteration and `resolveLp` sub-splits. |
| `HBS_FJ_DEBUG`, `HBS_PADM_DEBUG`, `HBS_FJ_CHECK` | Documented as `set/unset`; all three now go through `hbs_env_on(..., false)`, so `=0` does NOT enable. |
| `HBS_PARALLEL_START_SECS` | Named and bannered as seconds, but `HighsMipSolver.cpp:1408-1414` denominates the threshold in simplex ticks whenever `det_effort()` is on — which is the default. (Undocumented knob, so this is a code/name mismatch rather than a doc one.) |
| `HIGHS_COMPL_PAR`, `HIGHS_COMPL_CAND_MULT`, `HIGHS_COMPL_GLOBALIZE*`, `HIGHS_COMPL_GLOBAL_STATS`, `HBS_CUT_ANCHOR_MINSHIFT` | All described without noting they are unreachable under the `-C root` default. |
| `HBS_CUT_MINSCORE` (in-code) | `HighsComplementarityCuts.cpp:463` says "0 = off (default)"; `:475` returns **2** when unset. Same stale framing at `:442` and `HighsComplementarityCuts.h:89`. |
| root cut cap (in-code) | `HighsComplementarityCuts.cpp:2455` and `:2463` still say "the fixed cap 100". It is `HBS_CUT_ROOT_LIMIT`, default **30** since 2026-09-09 (the `:2501` comment block is correct). |

### E. Parsing inconsistencies (latent; report only)

`env_flag.hpp` exists precisely to prevent this, but roughly twenty sites still use raw
`getenv` / `atoi` / `atof`:

- **Presence-tests where `X=0` ENABLES the feature**: `HBS_CUT_DIAG`, `HBS_CANDSTAT`,
  `HBS_DEPTHSTAT`, `HBS_FLOORSTAT`, `HIGHS_COMPL_GLOBAL_STATS`, `HIGHS_COMPL_ANALYTICS`,
  `HBS_DBGSOL_LPSCAN`, `HBS_CCUT_NO_BTRAN_REUSE`, `HBS_PROBE_TRACE`,
  `HBS_SD_CAPBOUND_DEBUG`, `HBS_SD_ROOT_AGG_DEBUG`, `HBS_SEEDED_CUTS_LOG`,
  `HBS_LAMBDA_CLEANUP_STATS`, `HBS_VERBOSE`, `HBS_C1D_ABSORB_STATS`,
  `HIGHS_MIP_LP_NO_SCALING`, `HBS_NODE_EDGEWT`, `HBS_FREEZE_NOGUARD`, `HBS_FREEZE_DEBUG`,
  `HBS_COUPLING_STATS`, `HBS_PROBING_TRACE`, `HBS_NODE_PROFILE`, `HBS_PLUNGE`.
- **`HBS_VERBOSE` is parsed two different ways**: `getenv` presence at
  `HighsMipSolver.cpp:106,175` and `HighsMipSolverData.cpp:4172`, but
  `hbs_env_on("HBS_VERBOSE", false)` at `instance_data.hpp:280`. With `HBS_VERBOSE=0` the
  MIP-side dumps turn ON while the instance diagnostics stay OFF. Latent only because the
  app writes `"1"` or unsets.
- **`HBS_SLATER=0` / `=off` ENABLES report-only mode** (`solver.hpp:219` is a raw `getenv`
  plus string compare).
- **`HBS_PADM_SEED=0` / `=off` selects PRIMAL** (`std::string(ps) != "dual"`,
  `app/RunHighsBilevel.cpp:261`) — and it sits between two knobs in the same block that DO
  use `hbs_env_*`, so it reads as an exception to the shared parser's convention.
- **`HBS_GREEDY_COUPLING_MAX` is raw `atof` with no validation**: a non-numeric value yields
  `0.0`, which silently disables greedy on every instance carrying any coupling row.
- **`HBS_SD_ROOT_AGG_DEBUG` is read twice with different parsers** — presence-test at
  `HighsSdRootAggregate.cpp:415` and `envFrac(...) >= 2.0` at `:417` — so `=0` still enables
  the dump.
- **`HBS_SD_DUAL_SEED` is read by two different parsers**: `envFrac` at the producer
  (`HighsSdRootAggregate.cpp:593`), `hbs_env_on` at the consumer (`kkt_heuristics.hpp:626`).
  They agree on `0`/`1` and diverge on words and fractions.
- **`HighsMipSolver.cpp:119` reports the PADM portfolio with `atoi(pf) != 0`** while the
  real gate uses `hbs_env_on`, so `HBS_PADM_PORTFOLIO=on` prints `padm-portfolio=off` while
  the portfolio actually runs.
- `HBS_DBGSOL_LPSCAN`'s `getenv` (`HighsComplementarityCuts.cpp:1597`) is not latched into a
  `static`, so it re-reads the environment on every node containing the reference point —
  the only knob in the tree paying a `getenv` per call.
- `kkt_heuristics.hpp:469` calls `fj_time_cap(data_out)` unconditionally, even when
  `fj_enabled_` is false.
- `reportRunBanner()` writes to raw `std::cout`, bypassing `log_options` / `output_flag`
  (`HighsMipSolver.cpp:124-158`).

## Deletion candidates

**Nothing here is a `dead`-class deletion.** Every knob below is live; the list is ranked by
how little would be lost by retiring it, so there is somewhere to start if the goal is
surface reduction rather than dead-code removal.

**Tier 1 — retire with no measurement (doc-only, or instruments that are inert by default).**

1. `HBS_VERIFY`, `HBS_BENCH_SNAP` — delete the two `solver_options.md` ROWS; the code is
   already gone. Zero risk. Resolve the `HBS_VERIFY` question first (Finding C).
2. `HBS_CANDSTAT`, `HBS_FLOORSTAT`, `HIGHS_COMPL_GLOBAL_STATS` — print-only counters whose
   every increment is node-only. Under the `-C root` default they emit an all-zero line or
   nothing at all. Keep only if node-cut work is expected to resume.
3. `HBS_CUT_MINSCORE_LOW` — doubly off-default: needs `-C node`/`both` AND
   `HBS_CUT_MINSCORE=1` (default 2).
4. `HBS_TREE_PLUNGE` — triple opt-in (`parallel=on` + `HBS_TREE_SUBTREE=1` + full ramp-up),
   and `subtreeActive()` outranks `HBS_PLUNGE` anyway.

**Tier 2 — retire by resolving a duplication or a settled question.**

5. `HBS_SD_CAPBOUND` — the doc itself says "prefer `HBS_SD_CAPBOUND_LAZY`, which sources
   `Z` from the real incumbent". The static hand-supplied `Z` is explicitly unsound on an
   undershoot.
6. `PADM_IPM_INIT` — duplicates what `HBS_PADM_IPM` reaches through the CLI option. Two
   independent env gates for one effect; keep one.
7. `HBS_DSE_CARRY` — only the `=0` arm still acts, and since 2026-09-09 the underlying
   option defaults OFF and is opted in at three named sites. The process-wide force-off is
   an A/B remnant of a gate that no longer exists.
8. `HBS_CCUT_NO_BTRAN_REUSE`, `HIGHS_MIP_LP_NO_SCALING`, `HBS_NODE_NO_PERTURB`,
   `HBS_NODE_EDGEWT` — pure A/B ablations of settled optimizations.
   `HBS_CCUT_NO_BTRAN_REUSE` is documented as producing bit-identical coefficients;
   `HBS_NODE_EDGEWT` is self-labelled EXPERIMENT and passes an unvalidated `atoi` straight
   into `setOptionValue`.
9. `HIGHS_COMPL_PROBE_PAR` — off-by-default parallel probe fan-out, measured
   net-neutral-to-loss, behind four preconditions.

**Tier 3 — the FJ family, as one decision.**

10. `HBS_FJ` has been default 0 since 2026-07-30, "dry or negative on all 11 instances
    measured". Twelve knobs hang off it; six are triple-gated behind `HBS_FJ_PAR=0`. This is
    the single largest surface reduction available (12 knobs plus `bilevel_fj.hpp` and
    `fj_padm_ladder`) — but it is a decision to retire a heuristic, not a cleanup, and it
    should be made on its own merits rather than as part of a knob sweep.

**Do NOT delete, despite being undocumented and/or off by default:** `HBS_DEBUGSOL_FILE`
(the fork binary's only path to the soundness instrument), `HIGHS_COMPL_CUT_CHECK_SOL`
(cut-validity checking, works in a normal build), `HBS_SD_CAPBOUND_MUT` and the five
`HBS_SDTEST_*` probes (mutation checking — a bound that cannot be scaled cannot be proven
binding), `HBS_DETERMINISTIC` and `HBS_TICKS_PER_SEC` (default-ON; the `=0` arm is the only
way to A/B wall-clock against work budgets), and the whole undocumented UL/LL presolve
layer (`HBS_LL_*`, `HBS_UL_*`, `HBS_LAMBDA_FBBT`) — 15 `live-default` per-rule gates that
are the only ablation the presolve work has.

## Suggested follow-ups (not done here)

1. Resolve Finding A (`HIGHS_COMPL_PROBE` bit 0) — in the code or in the doc.
2. Add doc rows for the 91 undocumented knobs, or at least the 40 that are `live-default`.
   The largest single gap is the UL/LL presolve layer, where `HBS_LL_PRESOLVE` appears only
   parenthetically inside another knob's row.
3. Route the ~20 raw `getenv`/`atoi` sites through `env_flag.hpp`, starting with
   `HBS_PLUNGE` (Finding B) and `HBS_VERBOSE` (the two-parser split).
4. Settle the `HBS_SEP_BOUND_STALL_K` contradiction between the code comment
   (`HighsMipSolverData.cpp:4753`) and `solver_options.md:99`.


## Per-file classification

### Group A — bilevel reformulation / solver / UL+LL presolve

| knob | class | read site (file:line) | default | what it does | doc? | conf |
|---|---|---|---|---|---|---|
| `HBS_C1D_ABSORB_STATS` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:215` | unset (off) | Presence-test running `report_c1d_absorption()`, a print-only audit of C1.d pins sitting on representative-only λ ubs | yes | high |
| `HBS_COMPL_BREAKDOWN` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1093` | off | Prints the registered complementarity-pair breakdown (row / var-lb / var-ub) | yes | high |
| `HBS_COUPLING_DIAG` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1407` | off | Prints the greedy coupling-gate numbers (`ul_rows`, rows with LL vars, `coupling_frac`) | no | high |
| `HBS_FJ` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1444` | 0 (off) | Enables the pair-aware Feasibility Jump heuristic (root FJ at `-j>=2`, node bursts); measured dry/negative, kept opt-in | yes | high |
| `HBS_FJ_NODE` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1474` | 1, but `&& fj_enabled_` | Node-level FJ burst; can only take effect when `HBS_FJ=1`, so inert on the default path | yes | high |
| `HBS_GREEDY` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:1367` | 1 (on) | `=0` disables the greedy follower-completion heuristic, which IS on by default | no | high |
| `HBS_GREEDY_COUPLING_MAX` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:1414` | 0.10 | Max fraction of UL rows containing LL vars before greedy is disabled; feeds the live gate | no | high |
| `HBS_GREEDY_FIRST` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:1364` | `threads==1` (on at `-j 1`) | Runs greedy before PADM on the serial path (and force-enables greedy); `=0` opts out | no | high |
| `HBS_HIGHS_OPTS` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1150` | unset | Experiment hook: sets arbitrary HiGHS options from a `k=v,k=v` string before the MIP solve | yes | high |
| `HBS_LAMBDA_DERIVED` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:285` | 1 (on) | `=0` suppresses `derive_and_apply_lambda_bounds` (closed-form λ ubs), except where the SD-exact gates make it mandatory | no | high |
| `HBS_LOAD_SOL` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1172` | unset | Loads a reference solution file as a MIP start | yes | high |
| `HBS_MIP_TIMING` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1145` | unset | Sets HiGHS `highs_analysis_level` to `128 \| atoi(v)` to turn on analysis clocks | yes | high |
| `HBS_NODE_HEUR_DRY_MAX` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:2898` | 8 | Consecutive dry Dive callbacks after which ALL node heuristics latch off (consumed `kkt_heuristics.hpp:885`) | no | high |
| `HBS_NODE_HEUR_POOL_FRAC` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:2905` | 0.02 | Combined node-heuristic wall budget as a fraction of the B&B limit (consumed `kkt_reformulation.hpp:2946`) | no | high |
| `HBS_PRESOLVE` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1135` (+1) | unset (HiGHS default) | Forwards its string to the HiGHS `presolve` option; `HighsMipSolver.cpp:158` only echoes it in the `[config]` banner | yes | high |
| `HBS_ROUND` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:1431` | 1 (on) | `=0` disables the LP-point rounding heuristic entirely (and with it FJ, which is gated on it) | no | high |
| `HBS_ROUND_NODES` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1436` | 0 (off) | Restores node-level re-fires of the rounding polisher; root rounding unaffected | yes | high |
| `HBS_R_COMPL_OES` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:1841` (+1) | 1 | `==1` makes `setup_sd_aggregate_root_template` attach the compl-substituted forms to every SD link; block is unconditional now | yes | high |
| `HBS_SD_CAPBOUND` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:461` (+1) | unset (`-1`) | Experiment: build the static SD McCormick rows with a hand-supplied incumbent capacity bound `Z` | yes | high |
| `HBS_SD_CAPBOUND_LAZY` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:520` | 1 (on) | `=0` stops `publish_capbound_links` publishing the per-link data the lazy `HighsSdCapBoundCuts` separator consumes | yes | high |
| `HBS_SD_EXACT` | live-default | `highs/bilevel/core/kkt_reformulation.hpp:2320` (+1) | 1 (on) | `=0` disables the exact SD row + leader binarization + complementarity drop on certified instances; `solver.hpp:424` is banner-only | yes | high |
| `HBS_SLATER` | live-diagnostic | `highs/bilevel/core/solver.hpp:219` | unset (off) | Opt-in Slater aggregate dual bounds: `1` report, `apply` tightens dual col ubs, `row` also adds the certificate row | yes | high |
| `HBS_SLATER_ALPHA` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1971` | unset (exact LP) | `=box` swaps the per-row `max C_i x` LP for interval arithmetic; reachable only under `HBS_SLATER` | yes | high |
| `HBS_SLATER_EXISTS` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:2210` | 0 (off) | Opt-in structural "exists"-bounds for interdiction duals; needs `HBS_SLATER=apply\|row` | yes | high |
| `HBS_SLATER_RELAX` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:2120` | 1+1e-4 | Headroom factor on each applied Slater bound, clamped to `>=1`; reachable only under `HBS_SLATER` | yes | high |
| `HBS_WRITE_MODEL` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1186` | unset | Writes the KKT model to the given path before solving | yes | high |
| `HBS_WRITE_PAIRS` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1195` | unset | Dumps the registered complementarity pairs in the written model's index space | yes | high |
| `HBS_WRITE_SOL` | live-diagnostic | `highs/bilevel/core/kkt_reformulation.hpp:1234` | unset | Dumps the full KKT-space solution at 17 digits after the solve | yes | high |
| `HIGHS_USERSOL_MIN_DEPTH` | live-diagnostic | `highs/mip/HighsMipSolverData.cpp:2823` (+1) | 0 (never `setenv`'d by default) | Depth gate for node LP publication; only set when `HBS_PADM_NODE_DEPTH`>0 | yes | med |
| `HIGHS_USERSOL_NODE_FREQ` | live-default | `highs/mip/HighsMipSolverData.cpp:2821` (+1) | `setenv`'d to 50 by the wrapper | Internal transport: set on the default path (padm `improve`), read into `usersol_node_freq_` to drive node LP publication | yes | high |
| `HBS_STRATCUTS` | live-default | `highs/bilevel/core/solver.hpp:285` | 1 (on) | `=0` skips `add_strategy_value_root_cuts`; code alive at `highs/bilevel/core/strategy_cuts.hpp` | yes | high |
| `HBS_VERBOSE` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:106` (+4) | off | `-V` transport: gates the raw run banner, root-timing block, `Src:` legend, instance-structure diagnostics — all print-only | no | high |
| `HBS_LAMBDA_FBBT` | live-default | `highs/bilevel/core/ll_presolve.hpp:561` (+1) | 1 (on) | `=0` disables `lambda_fbbt_commit` (C3 stationarity FBBT committing finite λ ubs); independent of `HBS_LL_PRESOLVE` | no | high |
| `HBS_LL_DEADROWS` | live-default | `highs/bilevel/core/ll_presolve.hpp:201` | 1 (on) | `=0` disables the LL FBBT rows/bounds rule (`fbbt_rows_and_bounds`) | no | high |
| `HBS_LL_DOMBOUND` | live-default | `highs/bilevel/core/ll_presolve.hpp:204` | 1 (on) | `=0` disables LL presolve rule C1.d (`dominated_bounds`) | yes | high |
| `HBS_LL_DUALITY_FIX` | live-default | `highs/bilevel/core/ll_presolve.hpp:200` | 1 (on) | `=0` disables LL duality fixing (`duality_fixing`) | no | high |
| `HBS_LL_ELASTIC` | live-default | `highs/bilevel/core/ll_presolve.hpp:202` | 1 (on) | `=0` disables the LL elastic-chain rule (`elastic_chain`) | no | high |
| `HBS_LL_PRESOLVE` | live-default | `highs/bilevel/core/ll_presolve.hpp:169` (+1) | 1 (on) | Master gate of the whole C1 lower-level presolve; `=0` early-returns before any rule | no | high |
| `HBS_UL_DUALFIX` | live-default | `highs/bilevel/core/ul_presolve.hpp:115` | 1 (on) | `=0` disables `dual_fix_pure_leader` (pure-leader dominated-column fixings) | no | high |
| `HBS_UL_FBBT` | live-default | `highs/bilevel/core/ul_presolve.hpp:114` | 1 (on) | `=0` disables `fbbt_leader_boxes` (leader box tightening feeding LL presolve) | no | high |
| `HBS_UL_PRESOLVE` | live-default | `highs/bilevel/core/ul_presolve.hpp:107` (+1) | 1 (on) | Master gate of the upper-level presolve | no | high |
| `HBS_LOAD_TIMING` | live-diagnostic | `highs/bilevel/data/instance_loader.hpp:110` | 0 (off) | Per-step `[load]` wall-time lines (aux parse / MPS parse / post-processing) | no | high |

**Group A notes.**

- Zero dead/unreachable in this group. Slater machinery intact and called; strategy_cuts.hpp exists in-tree with a live default-on call path; HBS_R_COMPL_OES still meaningfully gates the surviving root-aggregation template.
- HIGHS_USERSOL_MIN_DEPTH med confidence: reachable via HBS_PADM_NODE_DEPTH or directly; changes tree behaviour when reached.
- Doc mismatches: HBS_STRATCUTS doc path `incl/highs_bilevel/strategy_cuts.hpp` stale (now `highs/bilevel/core/strategy_cuts.hpp`; also stale in paper_roadmap.md:293, todo.md:295). HBS_R_COMPL_OES row still describes `-R` as a flag. HBS_SLATER_ALPHA doc says "box fallback value (float)" but code only tests `== "box"`. HBS_SLATER_EXISTS doc says "skip the existence check"; code enables interdiction "exists"-bounds and additionally requires `apply`.
- Bugs (report only): HBS_VERBOSE parsed two ways (getenv presence at HighsMipSolver.cpp:106,175 + HighsMipSolverData.cpp:4172 vs hbs_env_on at instance_data.hpp:280) so `HBS_VERBOSE=0` turns MIP-side dumps ON but instance diagnostics OFF. HBS_C1D_ABSORB_STATS presence-tested so `=0` enables. HBS_GREEDY_COUPLING_MAX raw atof, non-numeric -> 0.0 silently disables greedy everywhere. HBS_SLATER raw getenv+string compare, so `HBS_SLATER=0`/`off` ENABLES report-only mode.

### Group B — heuristics (PADM / greedy / rounding / FJ) and deterministic effort

| knob | class | read site (file:line) | default | what it does | doc? | conf |
|---|---|---|---|---|---|---|
| `HBS_DETERMINISTIC` | live-default | `highs/bilevel/core/det_effort.hpp:32` | 1 (on) | `=0` switches every heuristic/PADM budget from tick-denominated work back to wall clock (13 live consumers) | no | high |
| `HBS_TICKS_PER_SEC` | live-default | `highs/bilevel/core/det_effort.hpp:41` | 2.1e8 | Simplex-ticks-per-second calibration; multiplies every seconds→ticks conversion on the default (deterministic) path | no | high |
| `HBS_FJ_STEPS_PER_SEC` | live-diagnostic | `highs/bilevel/core/det_effort.hpp:54` | 3.0e5 | FJ engine-steps-per-second calibration; sole consumer is `FjHeuristic::run` (`bilevel_fj.hpp:790`), i.e. only under `HBS_FJ=1` | no | high |
| `HBS_FJ_CHECK` | live-diagnostic | `highs/bilevel/core/bilevel_fj.hpp:797` | off | Brute-force cross-check of every event-sweep jump; prints `[fj-check] N sweep mismatches` | yes | high |
| `HBS_FJ_STALL_SECS` | live-diagnostic | `highs/bilevel/core/bilevel_fj.hpp:810` | 0.5 | Walk stall-exit threshold inside `FjHeuristic::run` | yes | high |
| `HBS_FJ_WALK_SECS` | live-diagnostic | `highs/bilevel/core/bilevel_fj.hpp:816` | `max(stall, cap/4)` | Per-walk restart cap inside `FjHeuristic::run` | yes | high |
| `HBS_FJ_SEED` | live-diagnostic | `highs/bilevel/core/bilevel_fj.hpp:823` | 0 | Shifts the FJ walk-RNG base seed (`42 + k*1000003`) for replicate studies | yes | high |
| `HBS_FJ_DEBUG` | live-diagnostic | `highs/bilevel/core/bilevel_fj.hpp:950` (+2) | off | Per-run FJ stats plus `[padm-pw]` / `[fj-burst] gated` lines on stderr | yes | high |
| `HBS_GREEDY_DOMBOUND_SHIFT` | live-default | `highs/bilevel/core/bilevel_greedy.hpp:91` | 1 (on) | `=0` drops the C1.d dom-shift list, so greedy's `extract_duals` stops aggregating `mu_j/\|a\|` into the witness lambda and its candidates get rejected on dual bounds | yes | high |
| `HBS_GREEDY_DEBUG` | live-diagnostic | `highs/bilevel/core/bilevel_greedy.hpp:151` (+2) | off | `[greedy-dbg]` seed/move/C1.d/follower-status traces | no | high |
| `HBS_ROUND_TRIES` | live-default | `highs/bilevel/core/bilevel_rounding.hpp:133` | 3 | Number of sigma-decode attempts in the non-KKT-consistent rounding path; `<2` stops after primal-trust | no | high |
| `HBS_ROUND_DEBUG` | live-diagnostic | `highs/bilevel/core/bilevel_rounding.hpp:570` | off | `[round-dbg]` traces + polish model `output_flag`, latched once per process | no | high |
| `HBS_PADM_DUAL_BOUNDS` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:183` | 1 (on) | `=0` leaves PADM's 2nd block free-ranged instead of intersecting it with the KKT model's dual column bounds | yes | high |
| `HBS_PADM_DEBUG` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:2048` (+4) | off | `[padm-*-dbg]` lines: node query, dual-bound adoption/violation counts, stall-rescue, serial-run exit stats | yes | high |
| `HBS_HEUR_POOL_K` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:517` (+1) | 1.5 | Multiplier sizing the shared root heuristic pool from root work spent; `<=0` reverts to per-heuristic fractions | no | high |
| `HBS_GREEDY_PARALLEL` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:451` | 1 (on) | `=0` forces the greedy/rounding side lanes sequential; also a precondition of `fj_par` | no | high |
| `HBS_FJ_PAR` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:463` | 1 (on) | `=0` drops the FJ bus lane for the sequential `fj_root`+ladder topology; needs `HBS_FJ=1` and `-j>=2` | yes | high |
| `HBS_SD_DUAL_SEED` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:626` (+1) | 1 (on) | One feature, two ends: `HighsSdRootAggregate.cpp:593` stores the SD-free plain root LP optimum, `kkt_heuristics.hpp:626` re-runs greedy+PADM from it as an alternate seed (keep-best) | no | high |
| `HBS_GREEDY_PADM_MULT` | live-default (`-j>=2`) | `highs/bilevel/core/kkt_heuristics.hpp:722` | 1.5 | Multiple of padm-root's runtime the parallel greedy lane may keep running before cancel | no | high |
| `HBS_GREEDY_MIN_SECS` | live-default (`-j>=2`) | `highs/bilevel/core/kkt_heuristics.hpp:724` (+1) | 2 | Floor of that greedy grace window (site 800 is the `-j 2` FJ-filler variant, FJ-only) | no | high |
| `HBS_NODE_HEUR_START` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:872` | 5 | Warm-up gate: no node heuristic (PADM/round/FJ) fires before this much heuristic-clock work | no | high |
| `HBS_ROUND_NODE_SECS` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:995` | 1 | Per-fire cap of the node rounding polish; unreachable unless `HBS_ROUND_NODES=1` (default off) | no | high |
| `HBS_FJ_NODE_SECS` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1071` | 1 | Per-fire cap of the node FJ burst; needs `HBS_FJ=1` (works at `-j 1`) | no | high |
| `HBS_ROUND_SECS` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:1686` (+1) | 5 | Time cap of root rounding (1686) and of the candidate polish lane (1260) | no | high |
| `HBS_FJ_SECS` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1309` | 2 | fj-root time cap; `fj_time_cap()` is called on the default path but the value is discarded unless `HBS_FJ=1` and `-j>=2` | yes | high |
| `HBS_FJ_BURST` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1458` | 1 (on) | `=0` disables the FJ→PADM ladder; only caller is the serial `fj_root` hit path (triple-gated) | yes | high |
| `HBS_FJ_BURST_SECS` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1462` | 0.5 | Per-burst budget in that ladder (same triple gate) | yes | high |
| `HBS_FJ_BURST_MAX` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1465` | 4 | Max burst→re-solve rounds in that ladder (same triple gate) | yes | high |
| `HBS_FJ_BURST_FRAC` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1470` | 0.02 | Cumulative burst-time tax cap as a fraction of remaining B&B time; `<=0` disables the gate | yes | high |
| `HBS_PADM_PW` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1476` | 1 (on) | `=0` keeps the ladder's PADM re-solves uniform instead of weighting by FJ's per-pair GLS bump counts | yes | high |
| `HBS_PADM_PW_CAP` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1478` | 10 | Clamp `w_i in [1/cap, cap]` on those per-pair weights | yes | high |
| `HBS_STRATCUT_DIAG` | live-diagnostic | `highs/bilevel/core/kkt_heuristics.hpp:1710` | off | `[stratcut-diag]` line reporting strategy-value family-cut violation at the root LP and up to 20 node LPs | no | high |
| `HBS_PADM_PROBE` | live-default | `highs/bilevel/core/kkt_heuristics.hpp:1815` | 0.25 | Fraction of padm-root's budget after which a run that has closed zero ADM alternations is aborted (`probe_tick_limit`); `=0` disarms | no | high |
| `HBS_PADM_PORTFOLIO` | live-default (`-j>=2`) | `highs/bilevel/core/kkt_heuristics.hpp:1829` (+2) | 1 (on) | `=0` reverts root PADM to the single instance instead of `j - reserved_lanes` diversified workers; the two `HighsMipSolver.cpp` sites are `-V` banner text | yes | high |

**Group B notes.**

- Zero dead/unreachable. `FjHeuristic` and `fj_padm_ladder` are both fully present and called.
- FJ sub-knob reachability tiers under `HBS_FJ=1`:
  * any `-j` (node bursts): `HBS_FJ_STALL_SECS`, `_WALK_SECS`, `_SEED`, `_CHECK`, `_DEBUG`, `HBS_FJ_STEPS_PER_SEC`, `HBS_FJ_NODE_SECS`.
  * `HBS_FJ=1` + `-j>=2`: `HBS_FJ_PAR`, `HBS_FJ_SECS`.
  * `HBS_FJ=1` + `-j>=2` + `HBS_FJ_PAR=0` (triple-gated; `fj_padm_ladder` has exactly one caller, `kkt_heuristics.hpp:827`, on the `!fj_par` branch): `HBS_FJ_BURST`, `_BURST_SECS`, `_BURST_MAX`, `_BURST_FRAC`, `HBS_PADM_PW`, `HBS_PADM_PW_CAP`.
- All of group B is additionally gated on `relaxation_mode_ == LP_LP` (`kkt_reformulation.hpp:1478-1488` disables greedy/rounding/PADM-root under `-r mip-lp`), so here mip-lp REDUCES reachability rather than adding it.
- `HBS_PADM_PROBE` is live on both the portfolio and the serial padm-root path, in both det and wall mode: `probe_frac` -> `probe_ticks` -> `Options::probe_tick_limit`, consumed at `default_terminator.hpp:98` and `padm_heuristic.hpp:951/974`.
- `HBS_STRATCUT_DIAG`'s target is alive and internalized: `family_cut_violation` at `highs/bilevel/core/strategy_cuts.hpp:192`.
- Doc mismatches: `HBS_FJ_DEBUG`, `HBS_PADM_DEBUG`, `HBS_FJ_CHECK` are documented as `set/unset` but now go through `hbs_env_on(..., false)`, so `=0` does NOT enable.
- Bugs (report only): `HighsMipSolver.cpp:119` reports portfolio state with `atoi(pf) != 0` while the real gate (`kkt_heuristics.hpp:1829`) uses `hbs_env_on`, so `HBS_PADM_PORTFOLIO=on` prints `padm-portfolio=off` while the portfolio runs. Raw-`atof` seconds knobs (`HBS_ROUND_SECS=off` -> cap 0). `HBS_SD_DUAL_SEED` parsed by two parsers (`envFrac` producer, `hbs_env_on` consumer) that diverge on words/fractions. `kkt_heuristics.hpp:469` calls `fj_time_cap(data_out)` unconditionally even when `fj_enabled_` is false.

### Group C — complementarity intersection cuts (`HighsComplementarityCuts.cpp`, `HighsSeparation.cpp`)

Under the `-C root` default the ROOT pass runs and the NODE pass does not. Only five of
these 30 knobs touch the root pass at all; the rest are gated behind `!atRoot`
(`HighsComplementarityCuts.cpp:2357`) and need `-C node` / `-C both`.

| knob | class | read site (file:line) | default | what it does | doc? | conf |
|---|---|---|---|---|---|---|
| `HIGHS_COMPL_DYN` | live-default | `highs/mip/HighsComplementarityCuts.cpp:137` | 1e7 | Coefficient-dynamism rejection threshold in `buildCutForPair` (:1542) — root AND node | yes | high |
| `HIGHS_COMPL_PAR` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:150` | 0.9 | Cosine-parallelism filter in `selectNodeCuts` (:1868) — NODE only | yes | high |
| `HIGHS_COMPL_TILT` | live-default | `highs/mip/HighsComplementarityCuts.cpp:166` | 0.5 | α (s-bound) tilt fraction (:2186) — root AND node | yes | high |
| `HIGHS_COMPL_TILT_L` | live-default | `highs/mip/HighsComplementarityCuts.cpp:178` | 0.5 | β (λ-bound) tilt candidate fraction (:2201) — root AND node | yes | high |
| `HBS_CUT_TILT_BESTOF` | live-default | `highs/mip/HighsComplementarityCuts.cpp:190` | 1 (on) | Also build the untilted variant and keep the better score (:2212); `=0` restores blind α tilt | yes | high |
| `HIGHS_COMPL_CAND_MULT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:202` | 1 | Node candidate pool = mult × cut limit (:2525) — NODE only | yes | high |
| `HIGHS_COMPL_GLOBALIZE` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:213` (+1) | 2 | Shifted-apex globalization mode; every read is behind `!atRoot` — NODE only | yes | high |
| `HIGHS_COMPL_GLOBALIZE_MINREL` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:224` | 0.5 | Mode-2 relative-score gate for pooling the global companion (:2308) — NODE only | yes | high |
| `HIGHS_COMPL_GLOBALIZE_MAXDEAD` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:235` | 0.2 | Margin-death fraction latching the globalization kill-switch (:813) — NODE only | yes | high |
| `HIGHS_COMPL_BPC` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:253` | 1 (on) | Enables bound-product cuts (:870); `emitBoundProductCuts` returns unconditionally at the root (:858) — NODE only | yes | high |
| `HBS_CUT_ANCHOR_MINSHIFT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:269` | 1 (on) | Anchor-side choice in `buildGlobalizationTables` (:1083, :1140), called only under `globalize` — NODE only | yes | high |
| `HBS_CUT_DIAG` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:277` (+1) | unset (off) | `[cutdiag]` exit summary + `=2` per-cut `[cutrow]` lines (:2241); counters fire on both passes, print-only | no | high |
| `HBS_CANDSTAT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:343` | unset (off) | `[candstat]` candidate accounting; every increment is `!atRoot`, so it prints an all-zero line under `-C root` | no | high |
| `HBS_CUT_DEPTH` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:392` | 0 (off) | Hard depth cutoff for node cuts (:2369) — NODE only | no | high |
| `HBS_CUT_DEPTH_STEP` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:400` | 0 (off) | Decaying per-node accepted-cut cap (:2457) — NODE only | no | high |
| `HBS_DEPTHSTAT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:406` (+1) | unset (off) | Two print-only histograms: `[depthstat-cut]` (node only) and `[depthstat-round]`/`[depthstat-loop]` in `HighsSeparation.cpp:44`, which DOES fill on the default path | no | high |
| `HBS_CUT_MINSCORE` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:474` | 2 | Selects the add-time efficacy floor mode in `selectNodeCuts` (:1788) — NODE only | no | high |
| `HBS_CUT_MINSCORE_DEPTH` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:487` | 8 | Depth below which the score floor is not applied (:1788) — NODE only | no | high |
| `HBS_CUT_MINSCORE_F0` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:495` | 0.5 | Initial/only floor factor, used by both floor modes (:1795, :1808) — NODE only | no | high |
| `HBS_CUT_MINSCORE_LOW` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:1818` | 20 | Starvation-guard divisor `n/low_div`; read only inside the `nodeCutMinScore()==1` branch — needs `-C node`/`both` AND `HBS_CUT_MINSCORE=1` | no | high |
| `HBS_FLOORSTAT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:501` | unset (off) | `[floorstat]` score-floor accounting; incremented only inside `selectNodeCuts` — NODE only, print-only | no | high |
| `HIGHS_COMPL_GLOBAL_STATS` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:535` | unset (off) | `[compl-globalize]`/`[compl-bpc]` exit one-liner; all counted events are node-only, so nothing prints under `-C root` | yes | high |
| `HIGHS_COMPL_CUT_CHECK_SOL` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:561` | unset | Loads a reference point and reports cuts that cut it off (`debugCheckCut` :1949, BPC :985); works in a NORMAL build, covers root and node cuts | yes | high |
| `HBS_DBGSOL_LPSCAN` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:1597` | unset (off) | Scans all LP cut rows against the DebugSol reference; inside `#ifdef HIGHS_DEBUGSOL` AND `debugSolActive` — needs a DEBUGSOL build | no | high |
| `HIGHS_COMPL_ANALYTICS` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:1630` (+1) | unset (off) | One-shot `[compl-analytics]` pair/bound report at the first separation call (:2431) — fires on the ROOT pass | yes | high |
| `HBS_CCUT_NO_BTRAN_REUSE` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:2129` | unset (off) | Disables the `getBasisInverseRow`→`getReducedRow` BTRAN reuse (:2142, :2155) — both passes; pure A/B, coefficients bit-identical | no | high |
| `HBS_CUT_LIMIT` | live-diagnostic | `highs/mip/HighsComplementarityCuts.cpp:2444` | 0 (off) | Overrides `mip_complementarity_cut_limit`; `effective_limit` uses it only in the non-root arm (:2519) — NODE only | no | high |
| `HBS_CUT_ROOT_LIMIT` | live-default | `highs/mip/HighsComplementarityCuts.cpp:2516` | 30 | Cap on violated pairs turned into cuts per ROOT separation call (:2519) | yes | high |
| `HBS_CUTUSE_WINDOW` | live-diagnostic | `highs/mip/HighsSeparation.cpp:239` (+1) | 50 | Rounds before the `[cutuse]` detector latches `cutuse_phase_`; the counter DOES run by default but both consumers are inert then | no | med |
| `HBS_CUTUSE_MINFRAC` | live-diagnostic | `highs/mip/HighsSeparation.cpp:243` (+1) | 0.15 | Improving-round fraction below which `cutuse_phase_` latches to 2 (kill node cuts); same inert-consumer situation | no | med |

**Group C notes.**

- Zero dead/unreachable.
- `HIGHS_COMPL_BPC`: `emitBoundProductCuts` starts with `if (ctx.atRoot) return;` (:858, the rootnobpc-300 result), and node separation is off by default, so under the shipped default the knob cannot change anything. Reachable only under `-C node`/`-C both`, where its `=0` arm is a real feature switch.
- `HBS_CUTUSE_WINDOW`/`_MINFRAC`: contrary to the "never opens" note, the detector DOES run on the default path (`HighsSeparation.cpp:232` needs only `compl_mode && num_nodes != 0 && scaledOptimal`; node separation rounds still happen under `-C root` because they are gated by `mip_allow_cut_separation_at_nodes`, default true). But `cutuse_phase_` has exactly two consumers and both are inert by default: `HighsComplementarityCuts.cpp:2363` kills NODE cut generation (already off), and `HighsMipSolver.cpp:1464` shortens the plunge limit only when `max_num_workers > 1` (needs `HBS_HIGHS_OPTS="parallel=on"` plus `-j>=2`). Confidence med: could not rule out by reading that a sub-MIP or restart path re-reads the phase.
- All four `HBS_CUT_MINSCORE*` still feed the gate, none superseded. Default mode is 2, so `_LOW` (mode-1 only) is doubly off-default.
- Every print-only knob still has live `fprintf`s; none is an orphaned flag.
- Doc mismatches: the `HIGHS_COMPL_BPC` row (`solver_options.md:206`) reads as if the knob is live on the default path — root BPC is now skipped unconditionally. `HBS_CUT_ANCHOR_MINSHIFT` (:96), `HIGHS_COMPL_PAR` (:199), `HIGHS_COMPL_CAND_MULT` (:202), `HIGHS_COMPL_GLOBALIZE*` (:203-205), `HIGHS_COMPL_GLOBAL_STATS` (:207) are all described without noting they are unreachable under the `-C root` default. The `HBS_CUTUSE_LOG` tombstone (:117) says the counters "drive the node-cut phase" — true of the code, but the phase no longer steers anything by default.
- Stale in-code comments (report only): `HighsComplementarityCuts.cpp:463` says `HBS_CUT_MINSCORE` "0 = off (default)" but :475 returns 2 when unset (same stale framing at :442 and `HighsComplementarityCuts.h:89`); :2455 and :2463 still say the root cap is "the fixed cap 100" — it is `HBS_CUT_ROOT_LIMIT`, default 30 since 2026-09-09.
- Presence-test knobs where `=0` still ENABLES: `HBS_CUT_DIAG`, `HBS_CANDSTAT`, `HBS_DEPTHSTAT` (both sites), `HBS_FLOORSTAT`, `HIGHS_COMPL_GLOBAL_STATS`, `HIGHS_COMPL_ANALYTICS`, `HBS_DBGSOL_LPSCAN`, `HBS_CCUT_NO_BTRAN_REUSE`.
- Bug (report only): `HBS_DBGSOL_LPSCAN`'s `getenv` at :1597 is not latched into a static, so it re-reads the environment on every node containing the reference point — the only knob in this group paying a `getenv` per call.

### Group D — MIP driver (`HighsMipSolver.cpp` / `HighsMipSolverData.cpp`)

| knob | class | read site (file:line) | default | what it does | doc? | conf |
|---|---|---|---|---|---|---|
| `HBS_PROBE_TRACE` | live-diagnostic | `highs/mip/HighsMipSolverData.cpp:67` | off (presence-test) | `ProbeEnvConfig::trace`; stderr probe traces (10 consumers) plus the `trace_time` accumulators at :1390 | no | high |
| `HBS_PROBE_PERTURB` | live-default | `highs/mip/HighsMipSolverData.cpp:68` | 1 (on) | `ProbeEnvConfig::perturb` (:1158 serial, :2018 bg); `=0` zeroes `dual_simplex_cost_perturbation_multiplier` on the probe LP, load-bearing for the objective-bound bailout | no | high |
| `HBS_PROBE_FUTILITY` | live-default | `highs/mip/HighsMipSolverData.cpp:70` | 30.0 | `futility_secs` (:1375 → `futileAbort()`): aborts a probe pass that produced no decision after N effort-seconds | no | high |
| `HBS_PROBE_EVALPROP` | live-default | `highs/mip/HighsMipSolverData.cpp:73` | 2 (adaptive) | `eval_prop_mode` (:1411-1414): per-eval propagation of the forced side (0 never / 1 always / 2 adaptive) | no | high |
| `HBS_PROBE_DECPROP` | live-default | `highs/mip/HighsMipSolverData.cpp:74` | 8 | `dec_prop` (:1498): `applyDecision` cascade-propagation cadence | no | high |
| `HBS_PROBE_ADAPT` | live-default | `highs/mip/HighsMipSolverData.cpp:75` | 1 (on) | `adapt` (:1604, :1691-1697): per-side adaptive stall abort instead of the joint `stallCheck()` | no | high |
| `HBS_PROBE_STREAM` | live-default (`-j>=2`) | `highs/mip/HighsMipSolverData.cpp:76` | 1 (on) | `stream` → `cfg.stream_live` (:1843): bg probe publishes each fixing live vs batching at pass end | no | high |
| `HBS_PROBE_ZORDER` | live-default (`-j>=2`) | `highs/mip/HighsMipSolverData.cpp:77` | 1 (on) | `zorder` (:1819, :1857-1870): descending best-z re-sweep ordering in the bg probe | no | high |
| `HBS_PROBE_ROOTLB` | live-default | `highs/mip/HighsMipSolverData.cpp:78` | 1 (on) | `rootlb` (bg :1846/:1868 and serial :2228/:2290/:2304/:2336): enables the improving-solution lower-bound by-product sink | no | high |
| `HBS_PROBE_DUALPROOF` | live-default | `highs/mip/HighsMipSolverData.cpp:79` | 1 (on) | `dualproof` (bg :1847-1869, serial :2229-2337): harvests refutation dual proofs, applied as FBBT rows at :2389-2391 | no | high |
| `HIGHS_COMPL_REDCOST` | live-default | `highs/mip/HighsMipSolverData.cpp:977` (+1 echo) | 3 | Bitmask via `complRedcostMode()`; bit0→:2415, bit1→:1073, bit2→:1051, bit3→:4428 — all four bits have live consumers | yes | high |
| `HIGHS_COMPL_REDCOST_LOG` | live-diagnostic | `highs/mip/HighsMipSolverData.cpp:984` | 0 (off) | `complRedcostLog()`; log prints only (7 sites) | yes | high |
| `HIGHS_COMPL_PROBE` | live-default | `highs/mip/HighsMipSolverData.cpp:1124` | 7 | Bitmask via `complProbeMode()`; `&3` gate :1132/:2154, `&2` :1710, `&4` :1132/:2166/:2199/:2200, `&8` :2158, `&16` :1711. **Bit 0 has no dedicated consumer** — see notes | yes | high |
| `HIGHS_COMPL_PROBE_STALL_FRAC` | live-default | `highs/mip/HighsMipSolverData.cpp:1950` | 0.02 | Scaled term of `complProbeStallLimit()`; `<=0` disables the yield-stall abort entirely | yes | high |
| `HIGHS_COMPL_PROBE_STALL_MIN` | live-default | `highs/mip/HighsMipSolverData.cpp:1954` | 80 | Floor of the yield-stall limit | yes (grouped row) | high |
| `HIGHS_COMPL_PROBE_STALL_MAX` | live-default | `highs/mip/HighsMipSolverData.cpp:1958` | 160 | Cap of the yield-stall limit; `<=0` uncaps | yes (grouped row) | high |
| `HIGHS_COMPL_PROBE_BACKGROUND` | live-default (`-j>=2`) | `highs/mip/HighsMipSolverData.cpp:1972` (+1 echo) | auto = on for `-j>=2` | `complementarityBackgroundEnabled()`; gates `startBackgroundProbe` (:1980) and the serial-probe skip (:2131) | yes | high |
| `HIGHS_COMPL_PROBE_SERIAL` | live-default (`-j>=2`) | `highs/mip/HighsMipSolverData.cpp:2128` | 1 (on) | `serial_first`; `=0` returns 0 from `complementarityRootProbe` when bg probing is on (no-op at `-j 1`) | yes | high |
| `HIGHS_COMPL_PROBE_TIME` | live-default | `highs/mip/HighsMipSolverData.cpp:2136` | 5.0 | Cumulative serial-probe budget; gates pass start at :2154 and feeds `pass_budget`/`min_followup` | yes | high |
| `HIGHS_COMPL_PROBE_MIN_FOLLOWUP` | live-default | `highs/mip/HighsMipSolverData.cpp:2148` | `max(1, budget/5)` | Floor on the post-restart probe pass budget (:2151) | yes | high |
| `HIGHS_COMPL_PROBE_PAR` | live-diagnostic | `highs/mip/HighsMipSolverData.cpp:2239` | 0 (off) | `par_env`; fans the root probe scan across N workers (:2244-2320). Off-by-default experiment; needs `-j>=2`, `use_lp`, `pairs>=64`, not `seed_pseudocost` | no | high |
| `HBS_SEP_BOUND_STALL_K` | live-default | `highs/mip/HighsMipSolverData.cpp:4757` | 5 | Bound-tailing-off exit for the root separation loop (:4781-4783), under `mip_complementarity_root_cuts` (default true) | yes | med |
| `HBS_TREE_WORKERS` | live-diagnostic | `highs/mip/HighsMipSolver.h:192` (+1 echo) | `j+1` for pair models | Overrides `getMaxNumWorkers()`, which hard-returns 1 unless `options_mip_->parallel == "on"` — bites only under `HBS_HIGHS_OPTS="parallel=on"` + `-j>=2` | no | high |
| `HBS_TREE_SUBTREE` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:528` (+1 echo) | 0 (off) | Sets `mipdata_->subtree_mode_` (needs `getMaxNumWorkers()>1`); consumed :579, :593, :1459, :1478 — sticky per-worker subtree search, labelled EXPERIMENTAL in the code | no | high |
| `HBS_PARALLEL_START_SECS` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:1388` (+1 echo) | 2.0 | `par_start_secs` → `parallelArmed()` (:1408-1414) ramp-up threshold; `parallelArmed` returns false when `max_num_workers<=1`, so it needs `parallel=on` | no | high |
| `HBS_PARALLEL_START_NODES` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:1392` (+1 echo) | 5000 | Same `parallelArmed()` node threshold (:1415); same `parallel=on` precondition | no | high |
| `HBS_PLUNGE` | live-default | `highs/mip/HighsMipSolver.cpp:1455` (+2) | unset (adaptive: 100 serial / 15 parallel-with-cuts) | Forces the `plunge_limit` passed to `processNodes` (:1466-1473). Reached on the DEFAULT SERIAL path — the `env_plunge_set` branch precedes the `max_num_workers>1` branch | no | high |
| `HBS_TREE_PLUNGE` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:579` (+1 echo) | 100 | Sets `subtree_plunge_limit`, used only when `subtreeActive()` (:1462): `parallel=on` AND `HBS_TREE_SUBTREE=1` AND fully ramped up | no | high |
| `HBS_LAMBDA_CLEANUP_STATS` | live-diagnostic | `highs/mip/HighsMipSolver.cpp:1802` | off (presence-test) | Gates the `[lambda-cleanup]` stdout stats block in `cleanupSolve()` | yes | high |

**Group D notes.**

- Zero dead/unreachable. The parallel tree code is intact, not removed: `getMaxNumWorkers()` (`HighsMipSolver.h:184`) hard-returns 1 unless `options_mip_->parallel == "on"`; the option default is `choose`, and `HBS_HIGHS_OPTS` is applied at `kkt_reformulation.hpp:1150` before the MIP solve, so `HBS_HIGHS_OPTS="parallel=on"` genuinely reaches it. All five parallel-tree knobs are reachable in that opt-in configuration.
- `HBS_SEP_BOUND_STALL_K` med confidence: the code comment at :4745-4755 states that on the curated 434 at defaults no instance even reaches 6 rounds, so at k=5 the gate is asserted to be a no-op today. Non-default values (k=1,2) demonstrably change results, so it is not dead — but hard-coding 5 would provably change nothing. Open question: whether that measurement survived the 2026-09 cut-front changes.
- `HBS_PLUNGE` vs `HBS_TREE_PLUNGE`: `HBS_PLUNGE` overrides the GLOBAL plunge/barrier interval in the main node loop and is reachable on the plain default serial path; `HBS_TREE_PLUNGE` sets a PER-WORKER plunge length used only inside sticky subtree mode. In the priority chain at :1461-1473, `subtreeActive()` wins over `HBS_PLUNGE`, so setting both leaves `HBS_PLUNGE` inert.
- Doc mismatches:
  * **`HIGHS_COMPL_PROBE` bit 0 is not honoured.** `solver_options.md:180` says "Bit 0 = column-pair decisions". The only low-bit test in the code is `!(mode & 3)` (:1132, :2154), which gates the WHOLE pass on EITHER bit. The column loop at :1631 has no `mode & 1` guard and `order` is built unconditionally (`complementarityProbeOrder()` :2220/:2025). So `HIGHS_COMPL_PROBE=2` ("row pins only") still runs full column-pair probing. Bits 1-4 are correctly honoured.
  * `HIGHS_COMPL_PROBE` bit 1 description is stale: the doc says row-pin decisions are "applied only while the tree is empty", but :1710-1711 also allows them whenever `force_row_pins` is set, which the background side-probe sets unconditionally (:1862).
  * `HBS_PARALLEL_START_SECS` is no longer seconds by default: :1408-1414 denominates the threshold in synthetic simplex ticks whenever `det_effort()` is on (the default). Name and `[config]` banner both still say seconds.
  * The ten `HBS_PROBE_*` knobs, the four `HBS_TREE_*`/`HBS_PARALLEL_START_*` knobs, `HBS_PLUNGE`, `HIGHS_COMPL_PROBE_PAR`, `HBS_SD_ROOT_AGG_DEBUG` and `HBS_VERBOSE` have no `solver_options.md` row (the `HBS_PROBE_*` entries there are all `DELETED 2026-09` tombstones for DIFFERENT knobs).
- Bugs (report only): presence-test knobs where `=0` still enables — `HBS_PROBE_TRACE`, `HBS_SD_CAPBOUND_DEBUG`, `HBS_SD_ROOT_AGG_DEBUG`, `HBS_SEEDED_CUTS_LOG`, `HBS_LAMBDA_CLEANUP_STATS`, `HBS_VERBOSE`, and the behaviour-changing one, **`HBS_PLUNGE`**: :1455 presence-tests and :1457 does `max(1, atoi(...))`, so `HBS_PLUNGE=0` sets plunge length **1**, not "disabled". `reportRunBanner()` writes to raw `std::cout`, bypassing `log_options`/`output_flag` (:124-158).
- Banner-only sites (behaviour lives elsewhere): `HBS_PRESOLVE` `HighsMipSolver.cpp:158`, `HBS_PADM_PORTFOLIO` :119/:157, `HIGHS_COMPL_GLOBALIZE` :153, `HBS_VERBOSE` :106/:175 + `HighsMipSolverData.cpp:4172`.

### Group E — node LP / propagation / λ-cleanup / SD blocks / simplex / HPresolve / CLI

| knob | class | read site (file:line) | default | what it does | doc? | conf |
|---|---|---|---|---|---|---|
| `HIGHS_MIP_LP_NO_SCALING` | live-diagnostic | `highs/mip/HighsLpRelaxation.cpp:219` (+1) | unset (off) | Presence-test; sets node-LP `simplex_scale_strategy=0` and suppresses the MIP-level forward at :268 (A/B ablation) | yes | high |
| `HBS_NODE_EDGEWT` | live-diagnostic | `highs/mip/HighsLpRelaxation.cpp:229` | unset (uses `simplex_dual_edge_weight_strategy`, -1) | `atoi` override of the node-LP dual edge-weight strategy; self-labelled EXPERIMENT | no | high |
| `HBS_NODE_NO_PERTURB` | live-diagnostic | `highs/mip/HighsLpRelaxation.cpp:239` | unset (off) | `=1` zeroes `dual_simplex_cost_perturbation_multiplier` for the node LP only | no | high |
| `HBS_COUPLING_STATS` | live-diagnostic | `highs/mip/HighsLpRelaxation.cpp:1433` | unset (off) | Accumulates and prints per-node-LP Schur-border coupling histograms at exit | no | high |
| `HBS_NODE_LP_FAST` | live-default | `highs/mip/HighsLpRelaxation.cpp:1637` | 1 (on) | `=0` routes every genuine node re-solve back through `optimizeLp` instead of the `optimizeLpNodeResolve` fast lane | no | high |
| `HBS_FREEZE_NOGUARD` | **DELETED 2026-09-11** | `highs/mip/HighsLpRelaxation.cpp:1677` (+`highs/simplex/HEkk.cpp:3842`) | unset (off) | Disables the adaptive frozen-randvec latch-off guard at both the relaxation and HEkk layers | no | high |
| `HBS_FREEZE_DEBUG` | **DELETED 2026-09-11** | `highs/mip/HighsLpRelaxation.cpp:1683` (+`highs/simplex/HEkk.cpp:3844`) | unset (off) | Prints the `[freeze-guard] LATCH OFF` line when the guard fires | no | high |
| `HBS_FBBT_INFMARK` | live-default | `highs/mip/HighsDomain.cpp:88` (+4 use sites) | 1 (on) | Selects the infinity-removal mark in `updateActivityLb/UbChange` (:1632/:1686/:1809/:1866); `=0` restores the pre-fix delta-sign guard | no | high |
| `HIGHS_COMPL_PROP` | live-default | `highs/mip/HighsDomain.cpp:2919` | 5 | Bitmask of node-level complementarity propagation rules (1 col-pair, 2 slack→dual 0, 4 dual→row pin); `0` disables | yes | high |
| `HIGHS_COMPL_PROP_VERBOSE` | live-diagnostic | `highs/mip/HighsDomain.cpp:2925` | unset (off) | Sampled `[compl-prop]` call/change counters to stderr | yes | high |
| `HIGHS_COMPL_PROP_DYN` | live-default | `highs/mip/HighsDomain.cpp:3107` | 1e8 | Row max/min-coefficient dynamism ceiling above which the row-pair certificate is refused; the default IS the live constant | no | high |
| `HBS_LAMBDA_CLEANUP` | live-default | `highs/mip/HighsLambdaCleanup.cpp:26` | on (`atoi`; `=0`/`off` disable) | Master switch for the per-node dual-cleanup LP feeding pair ranking, prune and incumbent paths | yes | high |
| `HBS_USERSOL_DUAL_REPAIR` | live-default | `highs/mip/HighsLambdaCleanup.cpp:36` | on (`atoi`) | Re-derives a rejected user solution's duals via `repairAtFixedPrimal` instead of discarding it | yes | high |
| `HBS_LAMBDA_CLEANUP_DIAG` | live-diagnostic | `highs/mip/HighsLambdaCleanup.cpp:230` | unset (off) | One-shot `[lambda-cleanup-build]` closure report at structure build | yes | high |
| `HBS_LAMBDA_CLEANUP_W` | live-default | `highs/mip/HighsLambdaCleanup.cpp:414` | unset = `uniform` | `gap` switches the cleanup objective weights from 1.0 to `\|partner value\|` (consumed at :426) | yes | high |
| `HBS_USERSOL_REPAIR_ITERS` | live-diagnostic | `highs/mip/HighsLambdaCleanup.cpp:621` | unset (`-1`) → `max(10000, 20·n)` | Overrides the repair-LP simplex iteration cap; `0` = unlimited | yes | med |
| `HBS_LAMBDA_CLEANUP_RANK` | live-default | `highs/mip/HighsSearch.cpp:1786` | unset = `product` | `veto` switches the cleaned-dual branching re-rank to raw-score-with-veto-filter | yes | high |
| `HBS_BNB_TRACE` | live-diagnostic | `highs/mip/HighsSearch.cpp:19` (+3 use sites) | unset (off) | Stderr warning when an integer flip lands on a continuous column (:2050/:2202/:2371) | yes (stale) | high |
| `HBS_SD_CAPBOUND_DEBUG` | live-diagnostic | `highs/mip/HighsSdCapBoundCuts.cpp:31` (+`:125`, +`HighsMipSolverData.cpp:5460`) | unset (off) | Capbound column-space refusal, presolve-remap survival counts, and each `Z → N tightened rows` firing | yes | high |
| `HBS_SD_CAPBOUND_MUT` | live-diagnostic | `highs/mip/HighsSdCapBoundCuts.cpp:139` | 1.0 | Scales the emitted capacity bound for mutation testing; `<1` is deliberately unsound and warns loudly | yes | high |
| `HBS_SD_AGGREGATE_CORNERS` | live-default | `highs/mip/HighsSdRootAggregate.cpp:383` | 1.0 (on) | `=0` drops the per-family regime corner rows from the (unconditional, default) SD root block | no | high |
| `HBS_SD_ROOT_AGG_DEBUG` | live-diagnostic | `highs/mip/HighsSdRootAggregate.cpp:415` (+`:417`, +`HighsMipSolverData.cpp:3033`, `:3120`) | unset (off) | Corner-row dumps and `runSetup` infeasibility dumps; `>=2` prints the full support instead of 12 entries | no | high |
| `HBS_SD_AGGREGATE_ROWS` | live-default | `highs/mip/HighsSdRootAggregate.cpp:436` | 1.0 (on) | `=0` makes `addSdRootAggregateModelRows` return 0, skipping the whole presolve-end SD derivation and row append | no | high |
| `HBS_SD_ONEFACET_MIN_NNZ` | live-default | `highs/mip/HighsSdRootAggregate.cpp:536` | 10000 | Presolved-nnz floor above which the one-facet-per-link closed form may skip the probe + EF LPs; the default IS the live constant | no | high |
| `HBS_SD_ONEFACET_SHORTCUT` | live-default | `highs/mip/HighsSdRootAggregate.cpp:537` | 1.0 (on) | `=0` always runs the probe + EF LPs even where the corner is provably the exact projection | no | high |
| `HBS_SD_ROOT_AGG_ONLY_FAM` | live-diagnostic | `highs/mip/HighsSdRootAggregate.cpp:681` | 0 (all families) | Isolation filter: `12` = classic McCormick corners only, `f` = family `f` alone | no | high |
| `HBS_DEBUGSOL_FILE` | live-diagnostic | `highs/mip/HighsDebugSol.cpp:38` | unset | Supplies `mip_debug_solution_file` in `HIGHS_DEBUGSOL` builds — the fork binary's ONLY plumbing to the debug-solution soundness instrument | no | high |
| `HBS_DSE_CARRY` | live-diagnostic | `highs/simplex/HEkk.h:308` | unset (no force) | Only the `=0` arm acts: process-wide force-off of `simplex_carry_dse_weights`; it can no longer force it ON | yes | high |
| `HBS_NO_FROZEN_RANDVEC` | live-diagnostic | `highs/simplex/HEkk.cpp:1926` | 0 (off) | `=1` disables frozen random-vector reuse where `simplex_freeze_random_vectors` enables it (the node LP, set at `HighsLpRelaxation.cpp:249`) | yes | high |
| `HBS_EKK_DUAL_REUSE` | live-default | `highs/simplex/HEkkDual.cpp:37` (consumers :87, :1138) | on (`atoi`, `=0` disables) | `=0` forces `computeDual()` (BTRAN+PRICE) on every warm rebuild instead of reusing an exact `workDual_` | no | high |
| `HBS_EKK_OBJBOUND_FIRSTCHECK` | live-default | `highs/simplex/HEkkDual.cpp:44` (consumer :2884) | on (`atoi`, `=0` disables) | `=0` removes the immediate exact objective-bound recompute on the first perturbed-bound crossing, leaving only the density throttle | no | high |
| `HBS_PRESOLVE_TIMING` | live-diagnostic | `highs/presolve/HPresolve.cpp:122` | unset (off) | Per-phase presolve timing / work-counter / phase-yield lines to stderr | yes | high |
| `HIGHS_COMPL_FBBT_ROUNDS` | live-default | `highs/presolve/HPresolve.cpp:247` (+`check/TestPresolve.cpp:963`) | 2 | Scratch (C2) FBBT rounds run before the pair rules of each tighten call; `0` restores one-level certificates | no | high |
| `HIGHS_COMPL_FBBT_BUDGET` | live-default | `highs/presolve/HPresolve.cpp:260` | 1e8 | Nonzero-visit budget above which the scratch FBBT pass is skipped for that call | no | high |
| `HIGHS_COMPL_FBBT_LOG` | live-diagnostic | `highs/presolve/HPresolve.cpp:270` | unset (off) | Per-fixing evidence log (original indices) for the complementarity tighten rules | no | high |
| `HBS_PRC_STATS` | live-diagnostic | `highs/presolve/HPresolve.cpp:341` | unset (off) | Per-call anatomy of `detectParallelRowsAndCols` (hash build split, buckets, refusals, change witness) | yes | high |
| `HBS_EQ_DEFER` | live-default | `highs/presolve/HPresolve.cpp:3479` | on (`atoi`, `=0` disables) | `=0` restores the eager `equations`-set re-key instead of the batched `flushEquationReinserts` | yes | high |
| `HBS_COMPL_REDUNDANCY` | live-default | `highs/presolve/HPresolve.cpp:7366` | 1 (on) | Gates the C5 vacuous-dual pair release (`:7432` early-return); `=0` restores pre-C5 presolve | no | high |
| `HBS_COMPL_PROBE_PAIRSAFE` | live-default | `highs/presolve/HPresolve.cpp:8073` | 3 | Mode of the pair-resolving-pin refusal guard in `complementarityProbing` (3 = decline pins on already-finite-ub members) | no | high |
| `HBS_COMPL_PROBE_MAXFRUITLESS` | live-default | `highs/presolve/HPresolve.cpp:8612` | 2000 | Fruitless-streak cap (pairs probed since last commit) that truncates a probing pass | no | high |
| `HBS_PROBING_TRACE` | live-diagnostic | `highs/presolve/HPresolve.cpp:9030` | unset (off) | Prints `[compl-probing] commits: N` per probing pass | yes | high |
| `HBS_SEEDED_CUTS_LOG` | live-diagnostic | `highs/presolve/HPresolve.cpp:10456` (+`HighsMipSolverData.cpp:6145`, `:6195`) | unset (off) | `[sd-veto]` dup-col-merge veto reasons plus the `[sd-root-agg]`/`[sd-remap]` template-mapping counts | yes | high |
| `HBS_NODE_PROFILE` | live-diagnostic | `highs/mip/HighsSearch.cpp:918` (+11 more) | unset (off) | Arms 12 timing/counter accumulators plus the exit breakdown; every gated site has a symmetric untimed arm, so no decision reads it | yes | high |
| `HBS_PADM` | live-default | `app/RunHighsBilevel.cpp:252` | unset (CLI `improve`) | Overrides `padm_mode`; `off` disables the default-on root PADM heuristic entirely | yes | high |
| `HBS_PADM_PENALTY` | live-default | `app/RunHighsBilevel.cpp:254` | unset (CLI `0` = auto) | `atof` override pinning the PADM initial penalty (kills the auto low-open/scale-aware restart and portfolio diversification) | yes | high |
| `HBS_PADM_IPM` | live-diagnostic | `app/RunHighsBilevel.cpp:260` | 0 (off) | Turns on barrier+crossover for each PADM model's cold solve; documented measured-slower | yes | high |
| `HBS_PADM_SEED` | live-default | `app/RunHighsBilevel.cpp:261` | unset (`primal`) | `dual` swaps which block seeds the ADM (`padm_opts.seed_primal`) | yes | high |
| `HBS_PADM_NODE` | live-default | `app/RunHighsBilevel.cpp:264` | unset (CLI 50) | Node-PADM cadence; propagates to `HIGHS_USERSOL_NODE_FREQ`, which the fork's Dive-origin publisher reads | yes | high |
| `HBS_PADM_NODE_DEPTH` | live-diagnostic | `app/RunHighsBilevel.cpp:266` | unset (CLI 0 = no gate) | Min node depth for the PADM cadence; at the default the gate is never installed (`kkt_reformulation.hpp:1542` requires `>0`) | yes | med |

**Group E notes.**

- Zero dead/unreachable.
- Extra-care items verified: `HBS_DSE_CARRY` doc is CORRECT (force-off only, `dseCarryEnabled()` = `options_->simplex_carry_dse_weights && !env_forced_off`). `HBS_NO_FROZEN_RANDVEC` doc is CORRECT and the feature it disables is genuinely enabled (`HighsLpRelaxation.cpp:249` sets `simplex_freeze_random_vectors=true` for the node LP), so it is not a dead disabler. `HBS_EKK_DUAL_REUSE`/`HBS_EKK_OBJBOUND_FIRSTCHECK` are both default ON with real consumers in the dual simplex core — undocumented but load-bearing on every node LP.
- SD root aggregation: `addSdRootAggregateModelRows` is called unconditionally from `HighsMipSolverData::finalizeRootModel()` (:2561), self-gating only on `submip` and `tmpl.aggregate_root`. So `_ROWS`, `_CORNERS`, `_ONEFACET_MIN_NNZ`, `_ONEFACET_SHORTCUT` all tune the LIVE DEFAULT path; only `_ROOT_AGG_ONLY_FAM` (default 0 = all) and `_ROOT_AGG_DEBUG` are experiment/diagnostic.
- `HBS_NODE_PROFILE` confirmed print/accumulate-only at all 12 sites; each gated block has a symmetric untimed `else` (e.g. `HighsDomain.cpp:2842` vs `:2852` both call `propagateComplementarity()`).
- Doc mismatches: **`HBS_BNB_TRACE`** — the doc says "node-by-node B&B trace"; the code has no trace, only a single anomaly warning `[bnb] !!! int-flip cont col ...` at three sites. It is an integrality-flip assertion channel. `HBS_SEEDED_CUTS_LOG` additionally gates the `[sd-veto]` dup-col-merge veto reasons, undocumented. `HBS_NODE_PROFILE`'s doc describes only the FBBT-vs-node-LP split; the instrument has since grown driver-loop, in-eval, HEkk wrapper/solve/rebuild/iteration and resolveLp sub-splits across 12 sites.
- Bugs (report only): `HBS_PADM_SEED` uses `std::string(ps) != "dual"`, so `=0`/`=off`/`=no` all select PRIMAL — the opposite of the `hbs_env_*` convention used two lines above and below in the same block. `HBS_SD_ROOT_AGG_DEBUG` is read both as a presence-test (:415) and via `envFrac(...) >= 2.0` (:417), so `=0` still ENABLES the dump. `HBS_NODE_EDGEWT` is `atoi` with no range validation before `setOptionValue`, and a non-numeric value reads as 0 (Dantzig), not "unset". `HBS_PADM_PENALTY` raw `atof` (a typo like `1e` silently pins the penalty at 1.0).

## Appendix A — env knobs outside the 185-knob list

| knob | class | read site | default | what it does | doc? | confidence |
|---|---|---|---|---|---|---|
| `PADM_IPM_INIT` | live-diagnostic | `highs/bilevel/padm/padm_reformulation.hpp:150` | off | Barrier (`LP_METHOD=3`) for both PADM blocks' first cold solve. Duplicates what `HBS_PADM_IPM` reaches through the CLI option — two independent gates for one effect. | yes | high |
| `PADM_SOLVER_LOG` | live-diagnostic | `highs/bilevel/padm/padm_reformulation.hpp:157` | off | Turns on HiGHS `OUTPUT_FLAG` inside the PADM sub-solves. | yes | high |
| `PADM_DUAL_RESOLVE` | live-diagnostic | `highs/bilevel/padm/padm_heuristic.hpp:220` | off | Unset/`0` calls `use_primal_simplex()` for the warm re-solves; setting it keeps the solver default (dual simplex). | yes | high |
| `HBS_SDTEST_DEBUG` | live-diagnostic | `check/bilevel/TestSdBound.cpp:102` (+159, +275) | off | Per-sample primal/dual LP status + objective to stderr in `TestSdBound`. | partial | high |
| `HBS_SDTEST_MCAP` | live-diagnostic | `check/bilevel/TestSdBound.cpp:206` | unset | Clamps every `M_v` to a uniform cap to measure how loose `M_v = W(R(v))` is. | partial | high |
| `HBS_SDTEST_ZPAYOFF` | live-diagnostic | `check/bilevel/TestSdBound.cpp:226` | unset | Prints the vacuity diagnostic `sum_v 1/M_v` against `Phi` at a supplied incumbent `Z`. | partial | high |
| `HBS_SDTEST_CAPBOUND` | live-diagnostic | `check/bilevel/TestSdBound.cpp:292` | off | Asserts the per-sample, cutoff-free capacity-bound form. | partial | high |
| `HBS_SDTEST_CAPSCALE` | live-diagnostic | `check/bilevel/TestSdBound.cpp:314` | 1.0 | Scales the probed bound for the mutation check (0.9x must fail). | partial | high |

All eight are test / sub-solver diagnostics. The `HBS_SDTEST_*` five share one
`solver_options.md` row (`| HBS_SDTEST_CAPBOUND / _CAPSCALE / _MCAP / _ZPAYOFF |`), which
omits `HBS_SDTEST_DEBUG` — hence `partial`.

## Appendix B — stale `solver_options.md` rows (documented, no code)

Two rows in `solver_options.md` describe knobs that no longer exist anywhere in the tree
and are **not** marked `DELETED`:

| row | line | finding |
|---|---|---|
| `HBS_VERIFY` | `solver_options.md:65` | Documented as live ("Verbose complementarity violation report of the final solution"). No read site anywhere in the tree. Only surviving references are four planning mentions in `presolve_paper_analysis.md`. The row needs a `**DELETED**` marker (or the instrument needs restoring — `presolve_paper_analysis.md:576/598` treats it as the regression check for the presolve work). |
| `HBS_BENCH_SNAP` | `solver_options.md:144` | Documented as a knob of `scripts/bench_simplex.py`. Neither the knob nor `scripts/bench_simplex.py` exists in the tree. |

Every other name in `solver_options.md` with no read site already carries an explicit
`**DELETED**` / `REMOVED` marker, so the `DELETED` convention is otherwise being kept
faithfully.
