# Work and restart log

Started: 2026-10-22 22:30 UTC. Conservative elapsed-time checkpoint:
2026-10-23 03:00 UTC (90% of five hours). No quota-usage/reset API is available.
The user requested pause/resume near the five-hour usage limit; elapsed time is
only a fallback and does not establish when account limits reset.

Workspace initially empty with an unusable protected `.git` placeholder.
Created this child repository on branch `research/lp-lp-cuts`.
No remote URL supplied. The local GitHub CLI reports invalid authentication;
its initial check was inside the network-restricted sandbox, so verify network
and credentials with the permitted escalation path before concluding pushes
cannot work. Asked user for target repository while local work proceeds.

Parallel tracks: literature/prior art; proof and counterexamples; exhaustive
small-instance oracle; root agent implements cuts and experiments.

Candidate families: vertex value envelopes; robust affine follower policies;
improving-direction slack covers. Generic principles are established prior art.
Novelty is unverified. A key oracle requirement is to optimize whole tied
optimal follower faces, not just follower vertices.

## 2026-10-22 22:50–23:00 UTC: actual repository located

User pointed out that this is motherbase and the solver already lives at
`/home/tkleinert/repositories/highs-bilevel`. Verified hostname and read its
AGENTS.md, README, module map, development skill, relevant measured negatives,
and the evaluation repository's benchmark guidance. Initial GitHub authentication
failure was caused by the network sandbox; escalation verified authentication.

Fetched `origin/bilevel`, created isolated worktree at
`/home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree`
on `feat/lp-lp-response-cuts`, and imported this laboratory at
`research/lp-lp-cuts`. First upstream commit `4ff3e573c` is pushed.
Standalone research history remains referenced by the subtree squash commit.
Do all further work in the solver worktree, not the initial standalone copy.

Native solver sources/options have not changed. Research prototypes use
minimization / >= rows, unlike native follower maximize / <= conventions.
Existing cut pool is global-only: node-local policy cuts cannot be inserted
there without global recertification or a scoped sink. Outer-domain use of
leader rows needs explicit distinction from the native follower-certificate
regime rule; see integration notes.

Completed proof and regression milestones: joint maps strictly strengthen
leader-only value envelopes on a rational example; maps can fail even at
HPR vertices; maps plus box envelopes can fail together; hinge maps and
partitioned policies overcome examples; fixed-direction minorants have
the separating power of their blocker disjunction on bounded domains.

Numerical review found and repaired dropped tiny blockers, row/objective
scaling, residual amplification by nearly tangent directions, and invalid
tree lower-bound/incumbent reporting. Prototype refuses unsafe certificates.
All 48 current tests pass. No production speedup or publication novelty is claimed.

Initial benchmark attempts are superseded: they exposed useful numerical
failures. Completed results must come from a complete JSON output with explicit
rejection/failure accounting; partial `.progress.jsonl` files are checkpoints,
not completed campaigns. Timing columns are diagnostic (exploration overlapped),
not controlled HiGHS performance measurements. No evaluation database or
dashboard was modified.

## 2026-10-23 03:16 UTC: resumed after usage reset

Agents reported the five-hour account usage limit, with reset at 02:51 UTC.
The user explicitly resumed at 03:16 UTC. Files and completed experiments
survived. The public-model and basis-region modules had been saved before the
limit; completed their documentation and validation after resume.

All 65 tests pass, including seven BOLIB reference values. Broad generated
study (60 random + 4 constructed, root + three boxes), matched norm-selection
study (24 random + 4 constructed), public study (7 models), and spatial-tree
diagnostic (13 cases) are complete and committed. Numeric failures and weak
families are retained in the tables. Public examples show no improvement over
McCormick, which already closes their gaps.

The extended 60-instance norm-selection run was interrupted by the session
limit. Restarted it after resume; an uncapped LP stalled on a numerical case,
so added five-second certificate/refinement limits and safe refusal/fallback.
Auxiliary bound LPs now also have a five-second limit. The extended completed
JSON and final summary should be saved before closing the work.

03:28 UTC: extended run completed all 256 domains in `regularized60.json`.
On 60 generated models, both regularized affine and partitioned methods close
45/45 positive root gaps; local counts128/137 and131/137. McCormick closes
12/45 root and41/137 local gaps. Public7study matchesMcCormick, without a
stronger bound. Summaries exclude constructed examples from generated totals.
The final report explicitly distinguishes recorded rejection events from
unclassified no-candidate returns and primary-certificate fallbacks.

Added checkpoint resume support after the interrupted run; its focused tests
verify reuse and rejection of duplicate/incompatible records. Remaining work
at this note: final validation, commit/push completed extension, open draft PR.

03:32 UTC completion: all 67 tests pass; all four experiment JSONs have
complete expected coverage (256,112,256,28 domains), all recorded bounds are
within oracle tolerance, and local documentation links resolve. No research
process remains running. Completed artifacts and effort limits are pushed
through `4503ebea7`. Draft PR:
https://github.com/thkleinert/highs-bilevel/pull/48 (base `bilevel`).
The report and results distinguish novelty uncertainty, synthetic population
limits, numerical fallbacks, and the absence of native solver integration.

Branch `feat/lp-lp-response-cuts` has been pushed through `9a5b0d1f9`.
No native C++ code, solver defaults, benchmark database, or dashboard changed.
