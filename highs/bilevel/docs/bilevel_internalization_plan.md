# Migration Plan: Internalizing the HiGHS Bilevel Solver into the Fork

Status: **implemented 2026-07-13**. Standalone `highs-bilevel` in the fork; 16/16
CTest green; full detemplation done (BilevelModel + Policy/Problem templates removed,
reformulation targets Highs/HighsLp directly via `bilevel/data/highs_model_ops.hpp`).
Build systems: CMake is canonical (verified). Bazel has a best-effort
`highs-bilevel` cc_binary (unverified — no bazel toolchain in dev env). meson is
library+tests only (it builds no app target, not even `highs`), so no bilevel
meson target applies. Remaining: full benchmark sweep.

Fold the HiGHS-specific bilevel solver from the wrapper repo **into the HiGHS fork**
(`incl/highs_bilevel/highs`) so the fork becomes a self-contained, dedicated bilevel
solver. The wrapper repo stays intact as a multi-solver harness for the
*solver-agnostic* binaries (kkt, sos1_kkt, oa, sd, padm-standalone).

## Settled decisions (do not relitigate)

1. **Copy-and-adapt, not move/merge.** Wrapper keeps compiling untouched.
2. **`highs_bilevel` is intrinsically HiGHS-specific** (native complementarity branching)
   → moves wholesale into the fork, detemplated. `Policy/Problem/Visitor` templates and
   the `HGS_C_Wrapper` shim are dead weight it never needed. Retarget to `HighsLp`/`Highs`
   directly.
3. **Two reformulations kept, not merged:** KKT (`highs_bilevel/mps_aux_problem.hpp`) and
   PADM penalty-split (`padm_heuristic/mps_aux_problem.hpp`). Share only the parse layer.
4. **Two-tier bilevel data by lifecycle:** Tier 1 (`complementarity_pairs_` etc.) stays on
   `HighsLp`/`orig_model_`; Tier 2 (LL vars, `d_l`, C/D, partition) goes on a new
   solver-lifetime `BilevelSolverData`, keyed to ORIGINAL indices — never on the per-node LP.
5. **Composition, not rename.** New `BilevelSolverData` OWNS/DRIVES `HighsMipSolver`.
   Do NOT rename `HighsMipSolverData` (upstream-merge tax; MIP-LP/MIP-MIP make the MIP
   engine more load-bearing). Rename only fork-local surface (the app).

## Key code-grounded facts (from Plan agent)

- **`HGS_C_Wrapper`'s method set is a strict subset of the fork's `Highs` public API**
  (`Highs.h` already exposes `addComplementarityPair/RowPair`, `addProductTriple` -- since deleted,
  `addSeededCut`, `setSdTemplate`, `clearComplementarityData`). Detemplating = 1:1 retarget.
- **The MPS factory (`mps_aux_data_factory.hpp`) parses through the interface too**
  (`M_mps_model.read(mps)` → row-by-row queries). Detemplation maps this to
  `Highs::readModel` + `HighsLp`/`HighsSparseMatrix` field access. Deepest template tendril.
- **`HighsLp` Tier-1 storage is richer than assumed:** also `sd_template_`,
  `seeded_cuts_`, and the `bilevel_` annotations struct (`sd_capbound`,
  `product` -- the latter was the loose `product_triples_` field until it was
  migrated; see `presolve_raw_index_contract.md`).
- **No hard CPLEX/Gurobi includes** in the util/padm closure (only doc comments + a
  vestigial `M_gurobi_solution_time` member name).
- **PADM reachable set is 10 headers** (drop unreachable `extern_policy.hpp`).
- **Test contract is stdout-scraping:** `check_kkt_bounds.py` greps `Status:/Objective:/
  Best Bound:` (emitted by `default_visitor.hpp`). Fork binary must preserve CLI + output.

## Target layout inside the fork

```
highs/bilevel/
  core/   BilevelSolverData.{h,cpp}, bilevel_reformulation, bilevel_solver,
          strategy_cuts, bilevel_greedy, bilevel_options.h, status_codes.h
  padm/   padm_reformulation, padm_heuristic, padm_portfolio, shared_incumbent, ...
  data/   instance_data, aux_file_parser, aux_data, sparse_matrix, sparse_vector,
          variable_vector, model_builder, mps_aux_data_factory, model_sanity_checker,
          solution_handler, solution_checker, solver_parameters, pbc, file_handling,
          default_exception
app/RunHighsBilevel.cpp   (+ highs-bilevel-bin target, guarded by BUILD_BILEVEL)
```

Includes rewritten `<util/...>` → `"bilevel/data/..."` to avoid clashing with the fork's
own `highs/util/`. Namespace `highs::bilevel`.

## Checkpoints (fork must compile+link at each)

- **A — scaffold (serial, first):** create dirs + empty `RunHighsBilevel.cpp` main + CMake
  `highs-bilevel-bin` target behind `BUILD_BILEVEL`. Green: lib + `highs-bin` + empty bilevel bin.
- **B — leaf data layer (parallel after A):** copy pure-scalar leaves (sparse_*, instance_data,
  aux_*, pbc, file_handling, solver_parameters, default_exception); rewrite includes.
- **C — parse layer detemplated (serial keystone):** detemplate `mps_aux_data_factory` +
  `model_builder` to concrete `Highs`/`HighsLp`. Smoke: parse an instance, compare dims to wrapper.
- **D — KKT reformulation core (serial):** copy+detemplate `bilevel_reformulation`,
  `bilevel_solver`, options, visitor. Stub cuts/greedy/PADM. Wire the app. First e2e binary.
- **E — first correctness milestone:** `check_kkt_bounds.py` on easy+regression set,
  cuts/greedy/PADM off, must equal `reference_optima.txt`. **Standalone B&B+KKT milestone.**
- **F — strategy cuts + greedy (parallel after E):** detemplate both to take
  `Highs&`+`BilevelSolverData&`; un-stub; re-run cut-sensitive regressions.
- **G — PADM track (parallel, optional):** copy 10 padm headers, detemplate, re-enable
  callback root heuristic; confirm optima unchanged.

## Template-collapse (no big-bang)

- **Stage 1 — transient `BilevelModel` adapter:** non-templated class forwarding the ~30 used
  methods to an owned `Highs` (copy `hgs_c_wrapper` body minus `Solver_Wrapper`/options bases).
  Makes everything monomorphic and compiling with zero body edits.
- **Stage 2 — inline the adapter away file-by-file:** replace `BilevelModel&` params with
  `Highs&`/`HighsLp&`, deleting forwarders; testable after each file. Adapter may persist if a
  file resists — not required for T1 to ship.

## BilevelSolverData

Owns the `Highs` fed the reformulated LP; holds Tier-2 (`Instance_Data`), `RelaxationMode`,
reformulation choice, orchestration state, and original→model index maps (`M_first_*_idx`).
Reformulation writes into it; greedy/strategy_cuts read from it (replacing today's `M_data`).
Never enters the MIP engine's per-node structures.

## Build integration

- **CMake (primary):** append bilevel sources to the `highs` library in `cmake/sources.cmake`;
  add `highs/bilevel` to include dirs; add `highs-bilevel-bin` in `app/CMakeLists.txt` mirroring
  `highs-bin` (`OUTPUT_NAME highs-bilevel`, `UNITY_BUILD OFF`), guarded by `BUILD_BILEVEL`. Wire
  `FAST_BUILD` path first. Existing targets untouched beyond appended sources.
- **Bazel:** add `cc_binary` + fold sources into `:highs`; stub if not in CI, don't delete.
- **meson:** skip the app for now (library + `highs` app unchanged); TODO note.
- CTest: port `add_hbs_test*` macros into fork `check/`. The vanilla-vs-fork libhighs
  `LD_LIBRARY_PATH` hazard disappears (fork bin links fork lib directly) — a migration win.

## Verification

Oracle = current wrapper `highs_bilevel_solver` + `tests/reference_optima.txt`. Same
`check_kkt_bounds.py` drives both (identical CLI/output). Capture golden baseline first.
Compare optima at C (dims), E (KKT-only), F (cuts+greedy, `-j2`, pseudocost), G (PADM modes).
Objectives must match golden; node counts may differ. Keep the post-solve complementarity
verifier from `highs_bilevel_solver.cc:216-247`.

## Parallel vs serial

- Serial spine: A → C → D (+ Stage1→Stage2 within any one file).
- Parallel after A+C: B leaves, F strategy_cuts vs greedy (independent), full PADM track,
  Bazel/meson wiring, CTest harness.

## Risks

1. `highs/util/` vs bilevel util include clash → rename prefix to `bilevel/data/` during copy.
2. Factory double-uses the interface (build + parse) → parse detemplation is the deep step.
3. Reformulation registers via the same native API the fork's mip patches consume → one repo,
   no ABI boundary; keep the post-solve verifier.
4. Presolve index remapping vs Tier-2 original indices → map through `M_first_*_idx`; preserve
   the existing presolve/restart-disable guard when `product_triples`/`sd_template` installed.
5. Tier-1 copy/restart threading → keep call ordering build→slacks→configure→cuts→run_mip.
6. Callback captures `this` → ensure the `Highs` owner outlives `run()`; don't move it post-setCallback.
7. `OUTPUT_NAME` collision → binary named `highs-bilevel`, gated by `BUILD_BILEVEL`.
8. `UNITY_BUILD OFF` for bilevel TUs (ODR/name collisions).
9. Vestigial `M_gurobi_*` names → rename during T2 copy.
