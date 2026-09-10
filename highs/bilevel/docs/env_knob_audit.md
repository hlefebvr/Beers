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
