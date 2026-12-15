# Agent guidance

## Sources of truth

Read [README.md](README.md), then [the module map](beers/README.md)
for the subsystem being changed. This file records the current working
rules; private Claude memory is historical context, not an alternative
operating procedure. Later explicit user instructions take precedence.

- [Solver options](beers/docs/solver_options.md) owns current flags,
  environment knobs, defaults, and its policy on removed options.
- [Measured negatives](beers/docs/measured_negatives.md) records
  experiments already tried; read the relevant entry before proposing one.
- The evaluation repository owns benchmark operations and current baselines.
  Host names, checkout locations and machine access live there.

## Branches and shared work

The integration branch is `develop`; `main` is the stable branch and the
repository's default branch, and moves only at a release
([RELEASING.md](RELEASING.md)). Start a separate
feature branch from fresh `origin/develop` in a git worktree. Use
conventional branch names: `<type>/<short-kebab-topic>`, for example `fix/pair-remapping` or
`chore/agent-guidance`. Choose the type for the change (`feat`, `fix`,
`docs`, `refactor`, `perf`, `test`, `build`, `ci`, `chore` or `revert`);
do not add an agent-name prefix.
Reuse a suitable worktree only if it belongs to this task. Inspect status
and worktrees first; leave other agents' checkouts, edits, branches and
build directories alone. Do not stash, reset or clean a shared checkout to
make room for your work. Keep unrelated fixes on separate branches.

Commit and push the feature branch; open the PR against `develop` (a fix
during a release targets its `release/0.Y` or `hotfix/0.Y.Z` branch
instead, as RELEASING.md describes). Name the base explicitly, as in
`gh pr create --base develop`: a tool that falls back to the default
branch picks `main`. Use
Conventional Commit style PR titles: `type(scope): imperative summary`,
with scope optional, for example `fix(presolve): preserve pair bounds` or
`chore: consolidate agent guidance`. Use `area: imperative summary`
commit subjects, one logical change per commit. Every PR adds one line
under `Unreleased` in [CHANGELOG.md](CHANGELOG.md). Review and required
checks precede merging; once both are done, an agent may merge its PR into
`develop`. Agents never merge or push into `main` and never create, move or
delete tags; those steps of a release are the owner's.

## Bilevel implementation

Use the concrete types and `.h` / `.cpp` split already used by this layer;
do not introduce new templates in `beers/`. Its index aliases use
`int`; a migration to `HighsInt` is a separate decision.

Preserve the solver's contracts: follower rows are normalized to `<=`, the
stored follower objective uses maximize convention, and leader rows cannot
enter a follower-optimality certificate. Read the subsystem specifications
before changing reductions, pair remapping or cut validity. Bilevel presolve
pins bounds and suppresses pairs without shrinking original instance indices.
Beers is not a general LP or MIP solver: changes in the MIP, presolve or LP
layers serve bilevel models and need not preserve the behavior or speed of a
plain LP or MIP solve. The upstream unit tests kept in `third_party/highs/check`
are part of the test suite and must pass.

Any flag, environment knob, bitmask bit or default change updates
`beers/docs/solver_options.md` in the same commit. Follow that file's
current preamble: generic tombstone rows belong in git history, while its
`Removed options` section deliberately retains measured negative results.

## Validation and benchmarks

For code changes, use
[the development skill](.agents/skills/bilevel-development/SKILL.md).
CMake is the supported build route. Validate the actual changed worktree,
run the relevant `beers_*` cases (require a nonzero selection), and add the upstream unit tests
(`unit_tests_all`) when shared layers change. Model construction, relaxation and integrality work
also needs `mip-lp` validation: most registered end-to-end cases use `lp-lp`.
`mip-lp` is internal and runs only with `BEERS_ALLOW_MIP_LP=1`
(`beers/docs/solver_options.md`).
Documentation-only edits need link/content checks, not a solver rebuild or
a new benchmark.

A performance claim needs an A/B run of one build with only the change
switched, on a benchmark subset, with wrong answers checked against known
optima; on noisy trees (pure-pair models) judge on several seeds, not one.
Record the ratios and the instance set in the pull request
([CONTRIBUTING.md](CONTRIBUTING.md), "Performance changes").

Before benchmark work, read the evaluation repo's `AGENTS.md` and
`.agents/skills/curated-benchmark/SKILL.md`; it names the benchmark host.
Check load and active processes on the benchmark host. During a timing run,
do exploration and builds on another machine; do not launch competing runs
or builds on the benchmark host. At most three
concurrent single-threaded solver jobs are allowed for timing comparisons.
Multi-threaded solver experiments require their own matched configuration.
Never interrupt another tmux pane or kill solvers by a bare-name pattern;
identify the exact task, executable path and PID first.

A request to inspect the setup is not authorization to launch a campaign,
publish results or change the dashboard. Carry out those actions when they
are part of the user's requested scope. Current baselines come from the
live evaluation database, never a remembered table or a branch name.
