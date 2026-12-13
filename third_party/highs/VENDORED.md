# Beers and upstream HiGHS

Beers is a solver for **linear bilevel optimization** derived from
[HiGHS](https://github.com/ERGO-Code/HiGHS): the KKT reformulation's
complementarity conditions are enforced by native branch-and-bound rather than
by big-M binaries.  It is a hard fork of HiGHS 1.15.1; upstream releases are
not merged, single upstream fixes are ported.  HiGHS's presolve, MIP framework
and IPX interior point solver run underneath Beers, with the changes this file
points to.  Beers LP (`beers/lp/`), Beers' own dual simplex, solves every
simplex LP by default; the built-in HiGHS simplex is the alternative
`bilevel_simplex_solver=highs`, which the literature preset selects.  The
repository has no PDLP, no QP solver and no `highs` executable, and
`Highs::run` refuses a model with a quadratic objective.

This file is the one record of the fork's relation to upstream: its base, where
upstream's files live, which of the fork's changes are bilevel-specific, and
every patched upstream file.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Last upstream sync** | `608932cfb`; every commit after it is fork work |
| **Ports** | single fixes ported from later releases, recorded in [`PORTS.md`](PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/forked/`](../../beers/forked) and are Beers code, not patches |

```bash
git diff 04024d701 HEAD      # the fork, exactly: the base is an ancestor of HEAD
git log  04024d701..HEAD     # the fork's commits, none of them upstream's
```

That diff is the authoritative answer to "what changed".  This file does not
restate it in prose; for the vendored block it keeps one diff per patched file
(below).

## Where the files live

Almost every file the fork adds lives under `beers/` or `website/`.  The others
are the repository's meta files at the top level (`README.md`, `AGENTS.md`,
`CLAUDE.md`, `CHANGELOG.md`, `RELEASING.md`, `CONTRIBUTING.md` and the like),
`.agents/`, `.claude/`, `.github/workflows/ci.yml`, and the few files written
for Beers that live in this directory, listed under "Files written for Beers".

This directory holds upstream HiGHS in upstream's own layout: `highs/` (the
solver sources), `check/` (upstream's unit tests and test instances), `extern/`
(pdqsort, zstr, Catch), `examples/`, and upstream's `README.md`, `AUTHORS`,
`LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`.  It compiles into
the one library together with `beers/`.

The upstream files the fork changed most are Beers code under `beers/forked/`,
with their HiGHS names, next to the simplex interface of the solver object
(`beers/forked/lp_data/HighsSimplex.{h,cpp}` and `BeersSimplexSolver.{h,cpp}`)
and the cut helpers that vendored, forked and Beers files include
(`beers/forked/mip/HighsCutSafety.{h,cpp}` and `HighsCutSense.h`).

| Where the explanations live | |
|---|---|
| What Beers is, and how to build and run it | [`README.md`](../../README.md); upstream's README is [`README.md`](README.md) in this directory |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](../../beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](../../beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](../../beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](../../beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `beers/forked/lp_data/HighsLp.h`: `BilevelAnnotations` |

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated**, inert unless `HighsLp::bilevel_` is non-empty: everything
the `beers/` tree implements apart from Beers LP, the complementarity cut
separators, lambda-cleanup, complementarity propagation and branching, the
complementarity presolve routines, and the pair remapping.  They do not act on
a model without complementarity pairs.

The *compilation* is not separate: the bodies under `beers/` link into
`libbeers`, so they are built into every program that links it.  A change there
can break the build of every such program, upstream's unit tests included.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Beers LP (`beers/lp/`, `beers/lp_iface/`) | The simplex solver of every `Highs` object under the default `bilevel_simplex_solver=beers-lp`; upstream's unit tests select the built-in simplex (`check/TestMain.cpp`) |
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`beers/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked against pristine 1.15.1 by the LP agreement tests |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `HighsCutSense` | Fixes a class of silent wrong-answer bugs |
| `HighsDebugSol` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |
| Presolve dependent-equations search: work limit (`HPresolve.cpp`, `HFactor`) | Behaviour change on every model: the search's factorization stops after 3.2e9 matrix entries visited (a few seconds) where upstream stops after `max(1, min(0.01 x time limit, 1000))` s of wall clock, 1000 s without a time limit; a time limit inside the search stops presolve.  Rows removed are identical on the 19 `check/instances` models that run the search |

### No CI comparison with upstream on MIP models

The LP solver differs from pristine 1.15.1 only as `untuned_lp_side.md` lists,
and the LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}`
compare it with pristine 1.15.1 on a sequence of LP solves.  The MIP-layer
changes in the table above are argued result-preserving in-source; no CI check
compares the fork's MIP solver with upstream on non-bilevel models.  A
regression job against upstream on a MIPLIB subset would turn that argument
into a check.

## The vendored block

Every file here is verbatim v1.15.1, carries a patch recorded below, is a file
of v1.16.0, or is one of the few files written for Beers that live here because
they are generic utilities (listed below); the Beers-written headers vendored
files include live in `beers/forked/`.  [`patches/`](patches) holds one
unified diff per patched file, against the v1.15.1 file of the same upstream
path.  The manifest [`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv)
lists every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py manifest         # needs the v1.15.1 and v1.16.0 tags
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch,
when a patch file has no patched file, and when a file under `third_party/highs/`
or `beers/forked/`, tracked or not, is missing from the manifest.  `records`
keeps the "why" column; a new row starts with the kind of change it can tell
from the tags and is given its reason by hand.

`records` writes this whole file.  The text above the include exceptions is
`VENDORED_HEAD` in `beers/tools/standalone_split.py`: edit it there, then run
`records`.

## Merging develop into the ports branch

Develop has upstream's layout's paths (`highs/...`, `check/...`); the ports
branch has the split layout.  After each develop-to-ports merge:

1. Resolve the conflicts on the moved files: git follows the exact renames,
   so a develop change to `highs/mip/X.cpp` lands in
   `third_party/highs/highs/mip/X.cpp` or `beers/forked/mip/X.cpp`.
2. Place every file develop adds under `highs/`, `check/`, `extern/` or
   `examples/` by hand: `git mv` it to the place its rule gives
   (`third_party/highs/...`, or `beers/forked/...` for a new forked file), add
   it to `cmake/sources.cmake` with that path, and add a rule in
   `beers/tools/standalone_split.py` when it is written for Beers.
3. Run `manifest`, then `records`; give each new patched file its reason and
   update the reason of every row whose patch changed.
4. Run `check`, build, and run the tests.

## Includes of Beers headers

A vendored file includes vendored headers and the forked headers of
`beers/forked/`, never another `beers/` header, literally or through a relative
path.  The exceptions, kept by the check:

- `check/TestMain.cpp` includes `beers/core/feature_controls.h`

## Patched files

| file | + | - | why |
|---|---:|---:|---|
| `README.md` | 16 | 212 | retitled with a note that it describes upstream HiGHS, not Beers; badges, Meson and Nix builds, the `highs` executable and the Python, C, C# and Fortran interface sections removed |
| `THIRD_PARTY_NOTICES.md` | 0 | 50 | removed the notices of AMD, CLI11, METIS and RCM, which the tree does not contain |
| `check/CMakeLists.txt` | 79 | 453 | the Beers LP conformance run of unit_tests, a working directory of its own for it and for unit_tests_all, its pthread link under LTO, the LP agreement tests and beers/check; removed the instance tests, the Fortran and C API tests and the GPU PDLP branch; removed TestRanging and TestModelProperties with the ranging and ill-conditioning analysis; removed TestCrossover with Highs::crossover; removed the extra unit test build (`BUILD_EXTRA_UNIT_TESTS`), whose `check/highs-unit-tests` is not part of the tree |
| `check/SpecialLps.h` | 0 | 10 | removed blendingMaxLp, used only by the removed ranging test |
| `check/TestBasis.cpp` | 12 | 150 | removed the Basis-file and Basis-read cases with the basis file reader and writer they tested; the restart helpers load the saved basis with setBasis only |
| `check/TestBasisSolves.cpp` | 2 | 7 | 2913 restarts from a saved basis with setBasis instead of a basis file, without the basis writer's status checks |
| `check/TestCallbacks.cpp` | 0 | 12 | removed the HiPO case of the interrupt callback test; removed a dev_run basis write |
| `check/TestCheckSolution.cpp` | 0 | 44 | removed read-lp-file-basis, which tests the basis file reader on a reordered LP file |
| `check/TestFilereader.cpp` | 2 | 29 | removed the matrix-hessian-image case with the PBM image writer it tested; handle-blank-space-names expects the blank-name warning from the solution write that the removed basis write gave |
| `check/TestHighsHash.cpp` | 39 | 0 | test case for hash tree common-element search with 16-bit hash collisions |
| `check/TestHighsModel.cpp` | 3 | 1 | test expects an error for quadratic objectives since the QP solver is removed |
| `check/TestHighsVersion.cpp` | 0 | 9 | removed the checks of the compilation date and of the third-party notice |
| `check/TestIO.cpp` | 2 | 7 | removed a commented-out log callback line; console-file-callback-log opens and closes its log file through the option log_file instead of Highs::openLogFile |
| `check/TestInfo.cpp` | 0 | 26 | removed info-md and the info file writes of highs-info |
| `check/TestIpm.cpp` | 4 | 26 | removed the PDLP and HiPO solves of the infeasibility test |
| `check/TestIpx.cpp` | 1 | 0 | IPX test sets an unlimited time limit |
| `check/TestLpSolvers.cpp` | 2 | 142 | removed the PDLP and HiPO checks (those solver names are rejected) and the standard-form LP tests; removed the basis file options from highs-files-lp |
| `check/TestMain.cpp` | 30 | 5 | test runner pins the simplex solver and can select the Beers LP engine |
| `check/TestMipSolver.cpp` | 7 | 48 | removed the PDLP and HiPO cases and the mip_ipm_solver option checks; removed a dev_run info write |
| `check/TestOptions.cpp` | 2 | 95 | removed the PDLP and HiPO option tests; removed the options file cases (definitions-md, inf-value-options, incomplete-options-file-line) and the options file load and writes of internal-options and highs-options |
| `check/TestPresolve.cpp` | 2 | 8 | removed a commented-out call of getPresolveOrigRowsIndex; write-presolved-model passes the presolved model to the second solver object with getPresolvedModel instead of a model file |
| `check/TestPresolveRules.cpp` | 2 | 5 | removed the HiPDLP solve of the presolve-rules loop |
| `check/TestRays.cpp` | 0 | 50 | removed the infeasible-QP ray test |
| `check/TestRunData.cpp` | 0 | 27 | removed run-data-md and the run data file writes of highs-run-data |
| `check/TestSpecialLps.cpp` | 2 | 21 | removed HiPO and PDLP cases from special LP tests |
| `check/TestUserScale.cpp` | 0 | 59 | removed the QP user-scale tests |
| `examples/CMakeLists.txt` | 8 | 14 | builds the Beers user-heuristic example; removed the C and Python example builds |
| `extern/README.md` | 5 | 184 | rewritten for the remaining third-party code: dropped the app, highs_extras and GPU entries, names the users of Catch |
| `highs/HConfig.h.in` | 0 | 4 | removed the PDLP, HiPO and extras-library configuration macros |
| `highs/HighsRun.md` | 6 | 26 | describes the run actions without the removed `highs` executable, IIS writing and multiple objectives |
| `highs/io/HMpsFF.cpp` | 108 | 80 | speedup of the free-format MPS reader; reads the clock only every 1024th timeout check; removed allZeroed (no caller); removed the comment stripping behind a switch fixed to false |
| `highs/io/HMpsFF.h` | 3 | 5 | speedup of the free-format MPS reader: clock-read counter member; removed allZeroed (no caller) and the declaration of parseFile, which has no definition; removed mps_comment_chars, read only by that stripping |
| `highs/io/HighsIO.cpp` | 3 | 54 | removed external-API and BLAS banner; plain third-party notice line; removed highsReportLogOptions (no caller); removed highsInsertMdEscapes and highsInsertMdId, used only by the removed Markdown writers of options, info and run data |
| `highs/io/HighsIO.h` | 0 | 4 | removed highsReportLogOptions (no caller); removed highsInsertMdEscapes and highsInsertMdId |
| `highs/ipm/IpxWrapper.cpp` | 10 | 406 | removed the HiPO wrapper; records the IPX centring status; 1.16 port: free-row index bound check and slack columns on the reduced row indices |
| `highs/ipm/IpxWrapper.h` | 0 | 26 | removed the HiPO wrapper declarations |
| `highs/ipm/basiclu/basiclu.h` | 10 | 5 | equal to v1.16.0 (port); removed the includes of basiclu_solve_sparse and of the object solve and update functions (no caller) |
| `highs/ipm/basiclu/basiclu_factorize.h` | 9 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/basiclu_object.c` | 0 | 101 | removed basiclu_obj_solve_dense, basiclu_obj_solve_sparse, basiclu_obj_solve_for_update and basiclu_obj_update (no caller) |
| `highs/ipm/basiclu/lu_build_factors.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_factorize_bump.c` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_initialize.c` | 2 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.c` | 7 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.h` | 4 | 4 | equal to v1.16.0 (port); removed lu_solve_sparse (its only caller basiclu_solve_sparse is removed) |
| `highs/ipm/basiclu/lu_setup_bump.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_singletons.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basiclu_wrapper.cc` | 80 | 4 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basiclu_wrapper.h` | 6 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basis.cc` | 61 | 49 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basis.h` | 7 | 15 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/control.cc` | 0 | 4 | removed the parameters getter (no caller) |
| `highs/ipm/ipx/control.h` | 1 | 1 | time limit accessor for IPX; removed the parameters getter (no caller) |
| `highs/ipm/ipx/crossover.cc` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.cc` | 16 | 7 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.h` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/ipm.cc` | 4 | 2 | 1.16 port: IPX claims infeasible or unbounded only with a large primal or dual residual |
| `highs/ipm/ipx/iterate.cc` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/kkt_solver_basis.cc` | 10 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lp_solver.cc` | 0 | 244 | removed LoadIPMStartingPoint with MakeIPMStartingPointValid, GetParameters, GetIterate, GetBasis, GetKKTMatrix and SymbolicInvert, which only the removed C interface called; removed CrossoverFromStartingPoint, which only Highs::crossover called |
| `highs/ipm/ipx/lp_solver.h` | 2 | 93 | removed LoadIPMStartingPoint, GetParameters, GetIterate, GetBasis, GetKKTMatrix and SymbolicInvert, which only the removed C interface called; removed CrossoverFromStartingPoint, which only Highs::crossover called |
| `highs/ipm/ipx/lu_update.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lu_update.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/model.cc` | 0 | 259 | removed PresolveIPMStartingPoint and PresolveStartingPoint with the point scaling and dualization only they used (their callers are removed) |
| `highs/ipm/ipx/model.h` | 0 | 60 | removed PresolveIPMStartingPoint and PresolveStartingPoint with the point scaling and dualization only they used (their callers are removed) |
| `highs/ipm/ipx/splitted_normal_matrix.cc` | 63 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.h` | 8 | 2 | equal to v1.16.0 (port) |
| `highs/lp_data/HConst.h` | 19 | 92 | kHighsInvMacheps, centring status enum, memory-stop model status; removed the PDLP, HiPO, QP, IIS, refactor-pivot and model-analysis constants; removed the analysis-level bits for solver time, NLA time, MIP data and presolve time, which nothing reads; removed kRangingValueToStringTolerance |
| `highs/lp_data/HStruct.h` | 0 | 38 | removed RefactorInfo, HotStart and HighsLinearObjective (refactor reuse, hot start, multiple objectives); removed HighsLpMods::isClear (no caller); removed HighsIllConditioning and its record |
| `highs/lp_data/HighsCallback.cpp` | 37 | 0 | resets the Beers callback fields; trySolution through the user-solution certifier; a cloned solver keeps the host's simplex solver |
| `highs/lp_data/HighsCallback.h` | 96 | 1 | Beers callback fields: MIP solution query origins for dives and root rounds, the heuristic hook, synthetic ticks, the alternative root point, effective bounds, node depth, user-solution certification |
| `highs/lp_data/HighsInfo.cpp` | 2 | 76 | IPM centring status info field; removed writeInfoToFile and reportInfo (the info file writer); removed the PDLP and QP iteration counts, which no solver of the tree sets |
| `highs/lp_data/HighsInfo.h` | 8 | 29 | IPM centring status info record; initialises valid flag; removed writeInfoToFile and reportInfo (the info file writer); removed the PDLP and QP iteration count records, which no solver of the tree sets |
| `highs/lp_data/HighsInfoDebug.cpp` | 1 | 0 | handles the memory-stop model status |
| `highs/lp_data/HighsLp.cpp` | 3 | 15 | bilevel pair data counted in emptiness and cleared with the LP; removed HighsLpMods::isClear (no caller) |
| `highs/lp_data/HighsLpSolverObject.h` | 13 | 2 | solver object carries the Beers simplex solver, the solve kind and the IPM basis clean-up flag |
| `highs/lp_data/HighsLpUtils.cpp` | 11 | 234 | accepts all-continuous integrality with complementarity pairs; no presolve reduction summary for bilevel models; removed the LP analysis (analyseLp); removed getLpCosts, getLpColBounds and getLpMatrixCoefficient (no caller); removed removeRowsOfCountOne, called only behind a switch fixed to false; removed readBasisFile (its caller Highs::readBasis is removed) |
| `highs/lp_data/HighsLpUtils.h` | 0 | 16 | removed analyseLp; removed getLpCosts, getLpColBounds and getLpMatrixCoefficient (no caller); removed removeRowsOfCountOne; removed readBasisFile |
| `highs/lp_data/HighsModelUtils.cpp` | 5 | 104 | memory-stop model status text and return status; removed analyseModelBounds; removed checkedVarHighsNonbasicStatus (no caller) |
| `highs/lp_data/HighsModelUtils.h` | 0 | 8 | removed analyseModelBounds; removed checkedVarHighsNonbasicStatus (no caller) |
| `highs/lp_data/HighsRunData.cpp` | 0 | 83 | removed writeRunDataToFile and reportRunData (the run data file writer) |
| `highs/lp_data/HighsRunData.h` | 0 | 18 | removed writeRunDataToFile and reportRunData (the run data file writer) |
| `highs/lp_data/HighsSolution.cpp` | 6 | 107 | removed the PDLP wording of the solution checks; IPX may solve fewer rows than the LP (assert); formSimplexLpBasisAndFactor lives with the built-in simplex adapter (HighsSimplex.cpp); removed lpNoBasisKktCheck (no caller); removed the KKT report behind the switch printf_kkt, fixed to false |
| `highs/lp_data/HighsSolution.h` | 0 | 4 | removed lpNoBasisKktCheck (no caller) |
| `highs/lp_data/HighsSolve.cpp` | 22 | 101 | removed the PDLP and HiPO dispatch; simplex solves go through the object's simplex solver with a solve kind; the IPM clean-up honours the object's clean-up flag |
| `highs/lp_data/HighsSolve.h` | 0 | 4 | removed usePdlp and useHipo |
| `highs/mip/HighsCliqueTable.cpp` | 328 | 122 | several size-two cliques per edge in linked lists; the last active member of an equality clique is fixed before the clique is removed; clique extraction in compensated arithmetic with a scaled bound tolerance; cut rows recognised through the postsolve stack; row-bound changes on the domain stack skipped; clique partition through a neighbourhood index with work accounting and a time-limit stop; clique and variable-bound extraction from the rows stops at the time limit; no open-node pruning on a new edge (the forked node queue keeps no per-column node lists); cuts carry their sense; a probe-thread note |
| `highs/mip/HighsCliqueTable.h` | 28 | 5 | size-two clique lists; clique partition with a clique index and a time-limit stop; removed getPresolveFlag and getNumFixings (no caller) |
| `highs/mip/HighsConflictPool.cpp` | 49 | 1 | conflicts with row entries are not stored or synchronised; debugCheckStoredConflict hook on every stored conflict |
| `highs/mip/HighsConflictPool.h` | 0 | 4 | removed getModificationCount (no caller) |
| `highs/mip/HighsCutGeneration.cpp` | 73 | 65 | exact cut right-hand side (compensated products, transformed right-hand side in HighsCDouble, huge bound products rejected); tiny coefficients dropped through highsSafeDropTinyCoefficients, optionally skipped; cuts carry their sense |
| `highs/mip/HighsCutGeneration.h` | 21 | 3 | skipTinyDrop option for cut postprocessing and the finalized cut |
| `highs/mip/HighsCutPool.cpp` | 67 | 3 | deferred cut retraction and slot generations; addCut takes the cut's sense (a >= cut is negated); counts of a cut family's additions and deletions |
| `highs/mip/HighsCutPool.h` | 64 | 8 | cut retraction, slot generations and cut-family counters; addCut takes the cut's sense (HighsCutSense); agelim clamped to at least 1 in the ageDistribution resize; removed getRowNormalization (no caller) |
| `highs/mip/HighsDomainChange.h` | 22 | 2 | domain change can refer to a row (complementarity row branching) |
| `highs/mip/HighsFeasibilityJump.cpp` | 5 | 0 | skips feasibility jump when complementarity pairs exist |
| `highs/mip/HighsImplications.cpp` | 95 | 18 | debug-solution check of probing implications; row entries skipped when harvesting implications; best variable bounds from plain LP value and dual vectors; cuts carry their sense |
| `highs/mip/HighsImplications.h` | 8 | 8 | best variable bound lookups take plain LP value/dual vectors |
| `highs/mip/HighsLpAggregator.cpp` | 11 | 7 | LP aggregator reads the relaxation's views and drops a term only when it is negligible over the column's global bounds |
| `highs/mip/HighsLpAggregator.h` | 5 | 1 | LP aggregator holds the global domain |
| `highs/mip/HighsModkSeparator.cpp` | 26 | 25 | mod-k separator reads the LP through relaxation views |
| `highs/mip/HighsObjectiveFunction.cpp` | 3 | 2 | objective function passes the MIP solver to the clique partition (its time-limit stop) |
| `highs/mip/HighsObjectiveFunction.h` | 1 | 0 | objective function stores the MIP solver pointer |
| `highs/mip/HighsPathSeparator.cpp` | 61 | 53 | path separator reads the LP through the relaxation's views; exact cut right-hand sides (HighsCDouble path right-hand sides, multi-row transform, a cut whose untransform fails is dropped) |
| `highs/mip/HighsPrimalHeuristics.cpp` | 155 | 72 | the LP-based heuristics return at once on models with complementarity pairs, except under the exact strong-duality rows (`sd_exact_rows`), which a sub-MIP inherits; the sub-MIP takes its LP by value and an optional guessed cutoff with an LP iteration limit and a stop flag, and keeps pair lineage; heuristic LPs set their bounds in one range call and use the Beers LP heuristic and dive contexts; fixing-rate observations under a mutex; row entries on the domain stack skipped; removed the fixing-rate observation getters (no caller) |
| `highs/mip/HighsPrimalHeuristics.h` | 26 | 13 | mutex for the shared fixing-rate observations; sub-MIP signature with the guessed cutoff, LP iteration limit and stop flag; declaration of the complementarity LNS; removed the fixing-rate observation getters and getHeuristicRandom (no caller) |
| `highs/mip/HighsPseudocost.h` | 27 | 24 | pseudocost estimate for pushing a column down by a given distance; removed the observation-count, one-sided reliability and conflict-score getters (no caller) |
| `highs/mip/HighsRedcostFixing.cpp` | 37 | 31 | equal to v1.16.0 (port) |
| `highs/mip/HighsSeparator.cpp` | 2 | 1 | separator stores its name |
| `highs/mip/HighsSeparator.h` | 35 | 1 | separator name, node depth pointer, per-kind cut breakdown and counter reset for the solving report; removed getClockIndex (no caller) |
| `highs/mip/HighsTableauSeparator.cpp` | 8 | 10 | tableau separator reads the factorization, basis and edge weights through the relaxation's interface |
| `highs/mip/HighsTransformedLp.cpp` | 104 | 27 | exact right-hand side: transform and untransform carry it in HighsCDouble; a redundant variable bound falls back to the simple bound; same-bound option for the multi-row transform of the path separator; negligible terms by termIsZero; LP point and slack bounds read through the relaxation |
| `highs/mip/HighsTransformedLp.h` | 21 | 1 | exact cut right-hand side (HighsCDouble overloads of transform and untransform); unused bound type and multi-row transform start for the path separator |
| `highs/mip/MipTimer.h` | 0 | 426 | removed the HiPO clocks and the MipTimer class (MIP clock set-up and reports) |
| `highs/mip/feasibilityjump.hh` | 21 | 9 | the v1.16.0 file apart from callbacks passed by value: valid-range bounds for negative coefficients, score-sign fixes, a UINT_MAX loop exit, integer variable index in the row check, equality rows kept |
| `highs/model/HighsHessian.cpp` | 0 | 23 | removed scaleOk and isDiagonal (no caller) |
| `highs/model/HighsHessian.h` | 0 | 3 | removed scaleOk and isDiagonal (no caller) |
| `highs/model/HighsHessianUtils.cpp` | 0 | 66 | removed triangularToSquareHessian (no caller) |
| `highs/model/HighsHessianUtils.h` | 0 | 3 | removed triangularToSquareHessian (no caller) |
| `highs/parallel/HighsBinarySemaphore.h` | 8 | 4 | memory-ordering correctness fix in binary semaphore |
| `highs/parallel/HighsParallel.h` | 22 | 7 | cached default thread count (HIGHS_NO_DEFAULT_THREADS gives one); thread count of the executor the calling thread is attached to |
| `highs/parallel/HighsTaskExecutor.h` | 8 | 0 | query whether the calling thread has an executor |
| `highs/presolve/HPresolveAnalysis.cpp` | 0 | 17 | removed the rule-log reports behind switches fixed to false |
| `highs/presolve/HPresolveAnalysis.h` | 0 | 1 | removed the declaration of presolveReductionTypeToString, which has no definition |
| `highs/presolve/HighsSymmetry.cpp` | 54 | 4 | symmetry detection counts its work and stops on a stop check (empty result, stacks unwound); orbitope branching column on raw-pointer bounds |
| `highs/presolve/HighsSymmetry.h` | 29 | 17 | stop-check callback and raw-pointer bounds for symmetry detection; removed the component getters and the declaration of isomorphicToFirstLeave, which has no definition |
| `highs/presolve/PresolveComponent.cpp` | 4 | 7 | matrix edit limit and count; removed unused dual negation |
| `highs/presolve/PresolveComponent.h` | 4 | 2 | matrix edit counters; removed unused dual negation |
| `highs/simplex/HEkk.cpp` | 53 | 518 | work counters for the deterministic work clock (factor build ticks, price scan work); removed the row-extension option, the refactor-info hot start, the primal phase-1 dual store, the simplex analysis records and the algorithm argument of isBadBasisChange; an added row's basis status may be nonbasic (assert); removed clearEkkControlInfo, clearEkkNlaInfo and setNlaPointersForTrans (no caller); removed the simplex and factor timers, the hand-set debug reports (solve, time, basis, iteration, dual and proof reports), the DSE and rank-deficiency checks behind switches fixed to false, and debugReportInitialBasis; removed unscaleSimplex, used only by the ranging; removed the iterative refinement of the proof row behind a switch fixed to false and the dual-feasibility debug flag of setBasis (kDebugMipNodeDualFeasible, fixed to false) |
| `highs/simplex/HEkk.h` | 27 | 42 | work counters for the deterministic work clock; removed the refactor-info hot start, the primal phase-1 dual store and the algorithm argument of isBadBasisChange; removed clearEkkControlInfo, clearEkkNlaInfo, setNlaPointersForTrans, appendColsToVectors, appendRowsToVectors, getSimplexBasis and debugRowMatrix (no caller) and the declaration of getScalePointer, which has no definition; removed the simplex and factor timers and the debug-report flags and methods (debugReporting, timeReporting, debugComputeDual, debugReportInitialBasis, debugSimplexDualInfeasible); removed unscaleSimplex; removed debug_dual_feasible, set only behind a switch fixed to false |
| `highs/simplex/HEkkDebug.cpp` | 0 | 282 | removed debugRowMatrix (no caller); removed the debug reports (debugReporting, timeReporting, debugComputeDual, debugReportInitialBasis, debugSimplexDualInfeasible); debugInitialise keeps the solve counter |
| `highs/simplex/HEkkDual.cpp` | 65 | 277 | work counters for the deterministic work clock; dual phase 1 clears the free list; CHUZC stops at the time limit; removed the simplex analysis records; removed the simplex and factor timers and the iteration debug reports; removed the dual-feasibility warning read only from debug_dual_feasible |
| `highs/simplex/HEkkDualMulti.cpp` | 7 | 52 | work counters for the deterministic work clock; removed the simplex analysis records; removed the simplex and factor timers |
| `highs/simplex/HEkkDualRHS.cpp` | 1 | 25 | removed the simplex timer and a report switch fixed to false |
| `highs/simplex/HEkkDualRow.cpp` | 2 | 69 | removed the CHUZC analysis counters; removed debugFindInWorkData (no caller); removed the simplex and factor timers, the BFRT reports and the Devex weight report |
| `highs/simplex/HEkkDualRow.h` | 0 | 9 | removed debugFindInWorkData (no caller) and the declarations of reportWorkDataAndGroup and compareWorkDataAndGroup, which have no definition |
| `highs/simplex/HEkkInterface.cpp` | 0 | 13 | removed appendColsToVectors and appendRowsToVectors (no caller) |
| `highs/simplex/HEkkPrimal.cpp` | 38 | 243 | work counters for the deterministic work clock; removed the primal phase-1 dual store and the simplex analysis records; removed the simplex and factor timers, the iteration, hyper-CHUZC, col_aq and phase reports and the local iteration report |
| `highs/simplex/HEkkPrimal.h` | 0 | 4 | removed the hyper-CHUZC report switch and the local iteration report |
| `highs/simplex/HSimplex.cpp` | 0 | 5 | removed unscaleSimplexCost (no caller) |
| `highs/simplex/HSimplex.h` | 0 | 1 | removed unscaleSimplexCost (no caller) |
| `highs/simplex/HSimplexNla.cpp` | 16 | 86 | the per-solve LP check runs only at debug level cheap or higher; removed adding rows to the factorization and the refactor_info_.clear() call; removed setBasicIndexPointers (no caller); removed the simplex and factor timers, the DSE check and reportVector |
| `highs/simplex/HSimplexNla.h` | 4 | 17 | removed addRows; removed setBasicIndexPointers (no caller) and the declarations of passLpPointer and passScalePointer, which have no definition; removed the factor-timer arguments and reportVector |
| `highs/simplex/HighsSimplexAnalysis.cpp` | 2 | 1016 | removed the simplex analysis and reporting (operation, iteration and transformation-stage records); removed the simplex and factor timers |
| `highs/simplex/HighsSimplexAnalysis.h` | 2 | 253 | removed the simplex analysis and reporting (operation, iteration and transformation-stage records); removed the declaration of reportFreeListSize, which has no definition; removed the simplex and factor timers |
| `highs/simplex/SimplexConst.h` | 0 | 36 | removed the crash-strategy and NLA-operation enums; removed kDebugMipNodeDualFeasible, a switch fixed to false |
| `highs/util/HFactor.cpp` | 106 | 294 | work limit and kernel work counter in the factorization build, with the time check by pivot count or work; synthetic tick of the update; basic_index permuted through a buffer; removed the refactor-info reuse; removed the factor timer and the LU, progress, unit, singleton and Markowitz reports behind switches fixed to false |
| `highs/util/HFactor.h` | 52 | 61 | work limit, time limit and kernel work counter in the factorization; a column's minimum pivot respects the absolute pivot tolerance; removed addCols, deleteNonbasicCols, addRows, the refactor info and rebuild; removed getBaseIndex and invalidAMatrixAction (no caller) and the declaration of buildReportRankDeficiency, which has no definition; removed the factor-timer arguments |
| `highs/util/HFactorUtils.cpp` | 0 | 5 | removed refactor-info reuse; removed invalidAMatrixAction (no caller) |
| `highs/util/HVectorBase.h` | 1 | 1 | initialises packFlag |
| `highs/util/HighsCDouble.h` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/util/HighsComponent.h` | 0 | 2 | removed getData (no caller) and the declaration of setOptions, which has no definition |
| `highs/util/HighsHash.h` | 25 | 25 | precomputable sparse hash index factor; removed sparse_inverse_combine32 (no caller) |
| `highs/util/HighsHashTree.h` | 26 | 25 | common-element search compares every entry with the same 16-bit hash (collision fix); copying a list leaf with one node no longer reads past it; removed set_hash_chunk and get_num_entries (no caller) |
| `highs/util/HighsSparseMatrix.cpp` | 0 | 49 | removed createColwise (no caller) |
| `highs/util/HighsSparseMatrix.h` | 0 | 3 | removed createColwise (no caller) and the declaration of assessDimensions, which has no definition |
| `highs/util/HighsSparseVectorSum.h` | 4 | 1 | templated value accessor for exact sums |
| `highs/util/HighsTimer.h` | 3 | 35 | removed the HiPO analytic-centre clock (the IPX one takes its number); removed resetHighsTimer and writeAllClocks |
| `highs/util/HighsUtils.cpp` | 9 | 658 | termIsZero (negligible-term test over the column's bounds); the matrix nonzero count read from the column starts (correctness fix); removed the value-distribution, scatter-data, percentage and matrix-sparsity analysis; removed getNorm2 (no caller) |
| `highs/util/HighsUtils.h` | 5 | 83 | termIsZero declaration; removed the value-distribution, scatter-data, percentage and matrix-sparsity analysis; removed getNorm2 (no caller) |
| `highs/util/stringutil.cpp` | 110 | 17 | speedup of the free-format MPS reader: character-set table scanning |
| `highs/util/stringutil.h` | 4 | 20 | first_word helper for single-pass scanning; removed joinString and the text table's numColumns and sortRows (no caller) |

## Files written for Beers

Beers files that live in this block, because they are generic utilities.

- `highs/util/HighsCondVarWait.h`: a generic utility beside upstream's parallel code (a condition-variable wait ThreadSanitizer can follow); included by forked and Beers files

## Files from v1.16.0

Files with no v1.15.1 counterpart, identical to v1.16.0 (ported test instances).

- `check/instances/3359.mps`
- `check/instances/dominated-cols-container-overflow.mps`
- `check/instances/issue-2300.mps`
- `check/instances/issue-2900.mps`
- `check/instances/issue-3170.mps`
- `check/instances/issue-3171.mps`
- `check/instances/issue-3433.mps`
- `check/instances/issue-3451.mps`
- `check/instances/issue-3461.mps`
- `check/instances/issue-3478.lp`
- `check/instances/large-int-bounds.lp`

## Upstream files not in the tree

Files of v1.15.1 under `highs/`, `check/`, `extern/` and `examples/` that the fork removed, per directory.

| directory | files |
|---|---:|
| `check/` | 21 |
| `check/hipo_test_option_files/` | 1 |
| `check/instances/` | 15 |
| `examples/` | 20 |
| `extern/` | 8 |
| `extern/amd/` | 17 |
| `extern/blas/` | 2 |
| `extern/cli11/` | 1 |
| `extern/metis/` | 51 |
| `extern/rcm/` | 3 |
| `highs/` | 7 |
| `highs/interfaces/` | 4 |
| `highs/io/` | 2 |
| `highs/ipm/basiclu/` | 7 |
| `highs/ipm/hipo/` | 67 |
| `highs/ipm/ipx/` | 2 |
| `highs/lp_data/` | 7 |
| `highs/parallel/` | 1 |
| `highs/pdlp/` | 5 |
| `highs/pdlp/cupdlp/` | 30 |
| `highs/pdlp/hipdlp/` | 15 |
| `highs/presolve/` | 6 |
| `highs/qpsolver/` | 34 |
| `highs/simplex/` | 1 |
| `highs/test_kkt/` | 4 |
| `highs/util/` | 7 |
