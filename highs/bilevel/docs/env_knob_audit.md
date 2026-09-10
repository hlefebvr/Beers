# Environment-knob audit (2026-09-10)

Classification of every `HBS_*` / `HIGHS_*` environment knob read by the fork.
**This is a classification, not a deletion.** Nothing was removed; the owner decides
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

GROUP A NOTES:
- Zero dead/unreachable in this group. Slater machinery intact and called; strategy_cuts.hpp exists in-tree with a live default-on call path; HBS_R_COMPL_OES still meaningfully gates the surviving root-aggregation template.
- HIGHS_USERSOL_MIN_DEPTH med confidence: reachable via HBS_PADM_NODE_DEPTH or directly; changes tree behaviour when reached.
- Doc mismatches: HBS_STRATCUTS doc path `incl/highs_bilevel/strategy_cuts.hpp` stale (now `highs/bilevel/core/strategy_cuts.hpp`; also stale in paper_roadmap.md:293, todo.md:295). HBS_R_COMPL_OES row still describes `-R` as a flag. HBS_SLATER_ALPHA doc says "box fallback value (float)" but code only tests `== "box"`. HBS_SLATER_EXISTS doc says "skip the existence check"; code enables interdiction "exists"-bounds and additionally requires `apply`.
- Bugs (report only): HBS_VERBOSE parsed two ways (getenv presence at HighsMipSolver.cpp:106,175 + HighsMipSolverData.cpp:4172 vs hbs_env_on at instance_data.hpp:280) so `HBS_VERBOSE=0` turns MIP-side dumps ON but instance diagnostics OFF. HBS_C1D_ABSORB_STATS presence-tested so `=0` enables. HBS_GREEDY_COUPLING_MAX raw atof, non-numeric -> 0.0 silently disables greedy everywhere. HBS_SLATER raw getenv+string compare, so `HBS_SLATER=0`/`off` ENABLES report-only mode.

<!-- MAIN TABLE INSERTED BELOW -->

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
