# Reconciliation of agent notes

Reviewed 2026-10-09 against `origin/bilevel`, the tracked documentation,
and the Claude notes on the Mac and motherbase. These resolutions cover
standing development and measurement instructions, not a re-evaluation of
every historical research result. Private notes remain historical evidence;
`AGENTS.md`, the development skill, and the evaluation repo's benchmark
skill now own the operating instructions.

| Older instruction or conflicting claim | Current resolution | Evidence / destination |
|---|---|---|
| Commit directly to `bilevel` (now `main`), or reuse a shared checkout | Feature branch from fresh `origin/develop` in a task-owned worktree; agents merge into `develop` after review and green checks, only the owner merges into `main` (`RELEASING.md`) | `contribution-workflow.md`, `workflow-branches-only.md`, `shared-checkout-wipes-uncommitted.md`; `AGENTS.md` |
| Generic template wrappers in the bilevel layer | Concrete types, existing `int` aliases, `.h` / `.cpp` split; no new bilevel templates | `feedback-no-templates-bilevel.md`; development skill |
| Options tombstones must all be deleted (September 11), or all retained (September 17) | Follow the current options preamble: no generic tombstones, deliberate measured-negative `Removed options` exception | `solver-options-doc-policy.md`; `solver_options.md` |
| Exact heuristic determinism implies exact benchmarks under any load | Effort mode defaults on, but wall limits, wall safety caps, residual heuristic budgets and parallel races can alter outcomes | `solver-nondeterminism-root-cause.md`, `xu-coinflip-binary-layout.md`, `determinism.md`; evaluation measurement reference |
| All loaded-sweep statuses, objectives and node counts are load-independent | Timeout and budget-truncated results are load-sensitive; compare matched jobs, threads, limits and instance sets | `lottery-instances-and-jobs3-noise.md` corrected by the newer budget evidence; evaluation skill |
| Never compare time-limited runs at all | Report matched-budget bound/gap progress descriptively; differing incumbents are not objective disagreements or proof of correctness | `measured_negatives.md` measurement section; evaluation skill |
| Single-seed differences prove regressions, or a fixed ten-seed recipe applies to every change | Diagnose trajectory-sensitive movers with controlled repeats/seeds and family evidence; do not discard them solely because a named instance was once noisy | `pair-branching-noise-floor.md`, `lottery-instances-and-jobs3-noise.md`; evaluation measurement reference |
| A successful `ctest -R beers` exit proves tests ran | Require nonzero selected tests (`--no-tests=error`, or inspect the selection on older CTest); missing Python can suppress bilevel test registration | Current `beers/check/CMakeLists.txt`; development skill |
| A green bilevel suite covers relaxation/integrality changes in both modes | Registered end-to-end tests currently use `lp-lp`; validate `mip-lp` and model state too when those paths change. Old case counts and blanket PADM-coverage claims are stale | `bilevel-test-coverage-gaps.md`, current `beers/check/CMakeLists.txt`; development skill |
| Old branch names, test counts, knob names or unfinished TODOs describe the current tree | Check current source, git/worktree state, option docs and run provenance before acting; historical failures do not prescribe current workarounds | Development skill; module map and measured negatives |
| Worktree build isolation pins a benchmark | Copy executable and libraries, force library resolution to the pin, verify it and record the source commit | `shared-build-dir-contaminates-runs.md`, `runpath-does-not-pin-libhighs.md`; evaluation skill |
| A HiPO build adds a root LP race lane | The repository has no HiPO solver: IPX is the only interior point solver and the one race lane | `hipo-build-requirement.md`; `root_lp_racing.md` |
| Background probe/FJ should be removed because an old cleanup list says so | Historical proposals do not authorize changes; check the current tree and the owner's later decisions | `root-lp-racing-findings.md`, `parallel-cleanup-branch.md`; current option docs |

The note filenames above are provenance, not required files to install.
Mac notes came from `~/.claude/projects/-Users-work-Development-Repositories-highs-bilevel/memory/`;
remote notes came from `~/.claude/projects/-home-tkleinert-repositories-highs-bilevel/memory/`.
No machine-private memory or running Claude/tmux session is rewritten by
this migration. Keeping the resolutions in git makes them reviewable and
available without access to either Claude memory store.

Benchmark-specific conflicts (set choice, baseline lineage, verbosity,
publishing, credentials and database handling) are resolved in the evaluation
repository's `docs/agent-guidance-reconciliation.md`.
