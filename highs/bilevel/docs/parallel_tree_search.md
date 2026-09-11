# Parallel tree search

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Parallel tree search — narratives moved from highs/mip (staging)

## Sticky per-worker subtree mode: status (from HighsMipSolver.cpp, run)

HBS_TREE_SUBTREE=1 (EXPERIMENTAL, off by default). Its sticky warm-basis
machinery has a measured throughput edge (+5-16% nodes/s, ~2x scaling on 2
workers, better than the plunge model), but that does not yet convert to a
wall-clock win on hard instances: the bottleneck is one hard subtree, and
the extra throughput is spent on speculation that does not advance the
global bound. The correct unlock -- directing idle workers INTO the
bottleneck subtree without leaking its subtree-local proofs to the global
domain -- is the open follow-up. See project_parallel_tree_search memory for
the full analysis.

## What subtree mode costs the SHARED path (2026-09)

Kept, not deleted: the mode is off by default but carries a measured
positive result (+5-16% nodes/s, ~2x scaling on 2 workers), so it stays
available for the bottleneck-steering follow-up above.

It puts exactly one thing on the path every model takes: `anyWorkRemaining()`
replaces upstream's `while (!mipdata_->nodequeue.empty())` loop test, because
in subtree mode the global queue can drain while workers are still busy.
`aggregateLowerBound()` is NOT on the shared path -- both its call sites are
already `sticky ? aggregateLowerBound() : nodequeue.getBestLowerBound()`.

`anyWorkRemaining()` is the safe direction of the two possible tests: it
returns true whenever the upstream expression would, plus possibly more, so
at worst it costs one extra iteration -- whereas reverting to the upstream
expression could exit while a worker still holds a node.  What it must never
do outside subtree mode is keep the loop alive on worker-held work that
nothing will drain (a hang, not a fix).  Outside subtree mode the test is
only reached at a barrier, where workers have spilled back to the global
queue, so the two agree.  That is now ASSERTED rather than assumed, and the
assertion has been exercised on all 8 bilevel test instances at `-j 1` and
`-j 4`, plus the 41-case Debug ctest run: it never fired.

## Per-worker best-bound cadence (from HighsMipSolver.cpp, installNodes)

Each worker keeps a PER-WORKER best-bound cadence (own leaf counter): to
prove its subtree it must drive its own lower bound up, i.e. periodically
process its worst-bound node. A single shared cadence lets every worker dive
by estimate and nobody resolves the global min-bound node, so the aggregate
bound freezes.

## Deferred parallelization (from HighsMipSolver.cpp, run)

Stay serial (one worker, full plunges) until the instance proves it is long
enough to be worth parallelizing -- parallel tree search loses on instances
that finish in ~a second (setup + speculation + cut fragmentation never
amortize), and staying serial also lets the cut-usefulness detector settle
before workers spin up. Deferral is a PAIR-model tuning (short bilevel
instances lose on worker setup); plain MIPs keep the upstream behaviour of
ramping immediately.

## Plunge length / barrier interval adaptivity (from HighsMipSolver.cpp, run)

In subtree mode a worker stays on its own subtree, so each plunge runs much
longer between barriers -- fewer global syncs, and load imbalance is bounded
by one plunge chunk (rebalanced via spill). The non-subtree barrier interval
(= plunge length) governs how often worker cuts publish to the global pool.
Short plunge = fresher shared cuts, a big win ONLY when the cuts help; on
general* (cuts net-negative) it just adds search-order frontier churn. It is
adapted to the cut-usefulness detector (cutuse_phase_ == 1 means cuts are
confirmed helpful on this instance -- reliable, unlike globalize_phase_):
short plunge (15) only then, and only in parallel (serial keeps 100 to avoid
changing its search).

## Why cross-worker work-stealing is not done (from HighsMipSolver.cpp, post-plunge sync)

Cross-worker work-stealing (moving a busy worker's mid-search node to an
idle one) is deliberately NOT done. It leaks the donor subtree's local
dual/complementarity proofs into the global domain (the
fix_bnb_completeness failure mode) and produced wrong "optimal" results.
Sticky mode's throughput edge comes from the warm-basis stickiness itself,
not from stealing; idle workers simply pull remaining nodes from the global
pool in installNodes(). Directing idle workers INTO the bottleneck subtree
correctly is the open follow-up (see project_parallel_tree_search memory).
