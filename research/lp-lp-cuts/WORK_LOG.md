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
