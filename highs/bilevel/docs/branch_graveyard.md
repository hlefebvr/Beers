# Branch graveyard index (triage 2026-09-21)

Owner decision at triage: **no graveyard tags — what goes goes.** Every
branch below was deleted (local and origin); their tips are gone once git
gc runs. This file is the record of what each one was and where the
durable result lives. Verdicts referenced as "memory: <name>" live in the
maintainer's session-memory notes; doc references are in this directory.

## Merged into the trunk (deleted as bookkeeping; content lives in `bilevel`)

`node-throughput`, `bound-pairs`, `c5-default-on`, `cut-and-sd-fixes`,
`heuristics-rework`, `cut-rework`, `soundness-fixes`, `sep-bound-stall`,
`knob-cull`, `probe-efficiency`, `docs-hygiene`, `cleanup-stack` (merged as
7057b8ca3, certified by run `cleanupstack2-300`), `cleanup-stack-rebased`
(same tip), `presolve-round2`, `follower-completion`, plus every 0-ahead
local pointer (`bilevel-latest`, `sq4x-throughput`, `padm-status`,
`sd-cosmetics`, `sd-row-sparsify`, `heur-inject-*`, `dominated-bound-pairs`,
`dualside-review-cleanup`, `bilevel-awareness-fixes`, `c-rootlp`,
`c1d-absorption-check`, `c1d-lb-side-v2`, `closedform-freedual-guard`,
`coupling-stats`, `fbbt-infremoval`, `greedy-aggregate-unify`,
`lambda-or30`, `lb-side-final`, `mushroom-sbdiag`, `newloss-profile`,
`padm-dual-pins`, `sd-plainseed-probe`, `usersol-repair-tuning`, ...).

`gate-coverage-fix` and `cpp-split` are contained in `kkt-restructure`
(pending sign-off) — deleted as branch pointers, commits reachable there.

## close-timelimits (25 commits) — fully harvested, then deleted

The 2026-09-16/17 time-limit triage campaign. Harvest map:
- `timelimit_triage_2026_09.md` (the campaign record, 520 lines) copied to
  this directory with a provenance header.
- The sound emptyCol handling for complementarity members (the kasai
  wrong-Infeasible fix) landed on the trunk independently as `5242ccbbb`.
- The SD gate C1/C2 coverage experiment (`HBS_SD_GATE_MIX`) was rebuilt as
  the default-on correctness fix on `kkt-restructure` (task #17).
- Everything else was negative-verdict experiments whose knobs existed only
  there (`HBS_PAIR_STRONG`, `HBS_ORACLE_LAMBDA_*`, `HBS_BRANCH_STATROW`,
  `HBS_SD_EF_FRAC`, `HBS_LAMBDA_CLEANUP_MAXSHARE`, `HBS_PROBE_DEADLINE_FRAC`,
  `HBS_ROOT_LP` selector); verdicts preserved in the harvested triage doc.

**NOT deleted — live work:** `log-cleanup` (worktree
`.claude/worktrees/logcleanup`) is the owner's active output-diet branch
(the sdVerbose -V gating series); wrongly listed here in this file's first
revision.

## Experiment branches with unique commits — verdict pointers

| branch | verdict / durable source |
|---|---|
| `sd-block-gate` (11) | staircase regime rows, default off; memory: sd-block-dual-aggregation |
| `sd-corner-prune` (8) | prune measured FLAT; the DOM duplicate-row finding is recorded (memory: sd-corner-pruning) — revisit only if SD row count ever matters |
| `corner-buildtime` (8) | PARKED-negative by owner; ~5-6% geo tax intrinsic; memory: corner-buildtime (NOTE: its "reusable pieces" existed only on the branch and are gone with it) |
| `sep-localcut-count` (7) | local-cut census; front closed — memories: local-cuts-bypass-pool-services, localcut-signal-bug-and-fix |
| `sd-node-aggregate` (7) | CLOSED DEAD, ~2 hard responders; memory: sd-node-aggregate |
| `restart-pairs` (6) | "STAGING ONLY" WIP; superseded by the merged heur-budget work |
| `z-lazy-sd` (5) | HBS_LAZY_SD=6 worthless; memory: z-persistent-sd-scaffold-dead |
| `sd-postagg-obbt` (4) / `sd-postagg-fbbt` (1) | post-append minting CLOSED NEGATIVE; memory: lambda-depth-diag |
| `padm-sd-cut` (4) | incumbent-anchored α NEGATIVE, selection win retracted; memory: padm-sd-cut-probe |
| `lambda-spatial-branching` (4) | 35→28 solved NEGATIVE; memory: lambda-spatial-branching-negative |
| `lambda-cert-probe` (4) / `lambda-depth-diag` (2) / `lambda-gate-probe` (1) / `diag-lambda-bounds` (1) | λ diagnostics; memory: lambda-depth-diag, linsd-binding-vs-helping |
| `sd-dy-overestimator` (3) | CLOSED NEGATIVE, substrate full / lift zero |
| `rlt-coupling` (3) | tier-1 tautological, tier-2 zero substrate; memory: rlt-coupling-negative |
| `c1d-full` (3) / `c1d-greedy-lb-release` (2) / `c1d-lower-bound-side` (1) | C1.d lb-side arcs; landed content merged (memory: duplicate-bound-compl-pairs, heuristic-dual-injection-contract) |
| `sd-lambda-obbt` (2) | block has NO content even unlocked; memory: sd-lambda-obbt-dead |
| `sd-cut-vs-row-mechanism` (2) | cut-pool delivery unfixable; memory: sd-row-vs-cut-mechanism |
| `sd-agg-disagg` (2) | disaggregation INERT; memory: sd-disagg-inert |
| `probe-dual-skip` (2) | no sound win under the SD block; memory + todo.md entry |
| `sd-kelley` (1) | iterated mixed-corner separation NEGATIVE; memory: sd-mixed-corner-gap |
| `second-presolve-pass` (1) | rejected; memory: presolve-fronts-vs-cplex |
| `soundness-fixes-2026-09` (1) | parked UNCOMMITTED state from 2026-09-09, superseded by the properly-committed cleanup/review merge (79a6de494) |
| `sib-diag`, `cutround-diag`, `atlanta-ip-heuristic-diag`, `fix-remap-affine-identity`, `fix-node-heuristic-waste` (1 each) | one-off diagnostics; findings absorbed into the cut-front/heuristic memories where they mattered |
| `implied-binary` (6, remote) | 2026-07 heuristic experiment; superseded by HBS_SD_EXACT's structural certificate |
| `branching-rules` (7, remote) | strong-branching harness, measured negative (its own commit title) |
| `probe-batch` (6, remote) | 2026-07 probe staging; superseded by the merged probe-efficiency trunk work |
| `local-cuts-revert` (1, remote) | HBS_LOCAL_CUTS restore experiment; front closed (memory: local-cuts-bypass-pool-services) |
| `probe-degenerate-redcost` (1, remote) | RCDIAG opportunity sizing; front closed (memory: probe-not-the-constraint) |
| `worktree-agent-*`, `wt-*`, `rebase-test`, `worktree-basis-invariance-closing` | session mechanics / agent worktree leftovers; no durable content |
