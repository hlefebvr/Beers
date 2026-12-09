---
name: bilevel-development
description: Implement or validate changes to Beers, the bilevel solver built on HiGHS, including shared MIP and presolve contracts. Use for solver code changes and diagnostics; benchmark launch and publishing belong to the evaluation repository.
---

# Bilevel development

Read [AGENTS.md](../../../AGENTS.md) and the relevant specifications linked
from [the module map](../../../beers/README.md). Work in an isolated
feature worktree based on `origin/develop`; never reuse another task's build.
Follow `AGENTS.md` for conventional branch names and PR titles.

## Build the source you are reviewing

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BEERS=ON -DBUILD_TESTING=ON
cmake --build build -j 3
ctest --test-dir build -R beers --output-on-failure --no-tests=error
```

Check the configure and build exit statuses. If reusing a build directory,
verify `CMAKE_HOME_DIRECTORY` in `build/CMakeCache.txt` points at this
worktree. Require that the selected bilevel tests actually ran: test setup
can skip registration when Python is unavailable. On an older CTest without
`--no-tests=error`, inspect `ctest --test-dir build -N -R beers` and require a
nonzero selection before running it. Do not infer that new source was built
from a green test report
on a stale executable. Use a fresh build directory if the source or toolchain
changed. Test counts are revision-dependent; do not require a remembered count.

Run focused checks during iteration, then the bilevel suite before calling a
solver change ready. Changes to shared MIP, presolve, LP or annotation paths
also need relevant ordinary HiGHS tests. The registered end-to-end cases
currently use `lp-lp`; they do not exercise the leader-integrality-preserving
`mip-lp` path, which is internal: set `BEERS_ALLOW_MIP_LP=1` to run
`-r mip-lp` (refused otherwise). For changes to model construction,
relaxation or integrality, validate both modes against the pre-change build
or independent known optima, and check column types/model state explicitly
where objective-only tests would miss a defect. For PADM changes, include
relevant enabled/disabled controls in the affected modes. Check current test
coverage rather than relying on old notes' case counts or claims that no
heuristic is asserted. A feature behind a gate needs a case that proves the
gate fired, and a matched control where appropriate.
For correctness instruments, demonstrate a failing control or other evidence
that the instrument was live; a silent assertion build is not sufficient.
Use current code and docs for instrument names, not old memory recipes.

## Contracts that change the review

- Follower rows use `<=`; the stored follower objective uses maximize
  convention. Translate literature signs accordingly.
- Leader boxes can enter a follower certificate; leader rows cannot.
- Bilevel reductions preserve original instance indexing. Changes to
  annotations or pair remapping must follow
  [the raw-index contract](../../../beers/docs/presolve_raw_index_contract.md).
- Complementarity changes below `beers` must remain gated so plain
  LP/MIP behavior stays intact.
- A reduction test must check the optimum or infeasibility against a sound
  control, not just that the process exited. Solver exit codes include
  infeasible and time-limit statuses; interpret them explicitly.
- Update [solver_options.md](../../../beers/docs/solver_options.md)
  in the same commit as any option or default change. Retain measured
  negative evidence in its deliberate `Removed options` section and
  [measured_negatives.md](../../../beers/docs/measured_negatives.md).

## Optional HiPO builds

For a task that needs HiPO, configure a separate build with `-DHIPO=ON`
and build `highs_extras` as well as the solver. The dynamically loaded
extras library is required for the AMD/METIS/RCM/BLAS bridges; building only
`beers` is insufficient. When benchmarking, include the extras
library in the pin and verify that the requested lane actually runs.
Do not assume `ldd` lists libraries loaded later with `dlopen`.

## Performance work

Read the relevant measured negatives before prototyping. Distinguish a new
idea from an extension and from an idea drawn from the literature. A change
in root bound, node count or synthetic ticks alone does not establish an
end-to-end speedup; ticks omit non-simplex work.

Use the evaluation repository's `curated-benchmark` skill for measurement.
When the benchmark host is running a timing campaign, build and explore on
another machine; the evaluation repository names the hosts. Benchmark
only an immutable executable/library pin; an isolated worktree build can
still change underneath its own live sweep. A benchmark request normally
means one feature configuration compared to the latest recorded baseline,
not re-running a simultaneous baseline arm.
