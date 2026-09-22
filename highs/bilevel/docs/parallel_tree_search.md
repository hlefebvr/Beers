# Parallel tree search

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## Status 2026-09-21: reachable again, and two corrections

* **Reachability.** Every mode below needs the HiGHS option `parallel=on`
  (`HighsMipSolver::getMaxNumWorkers()`), which nothing in the bilevel
  driver set after the `HBS_HIGHS_OPTS` env passthrough was culled on
  2026-09-11 (`af3c2e732`).  `-j N` alone sets `threads` only.  From
  2026-09-21 `highs-bilevel --parallel-tree -j N` sets it; `--seed <n>` and
  `--highs-option k=v` were added alongside (e.g.
  `--highs-option mip_search_simulate_concurrency=true` runs the parallel
  round structure serially, for a deterministic tree-growth measurement).
  The throughput numbers quoted below predate the cull and are
  **unreproduced** until re-measured through the flag.
* **The "work-stealing leaks proofs" contract is misattributed.**  The
  failure it cites is `0ae763f49` (dual proofs built under node-local row
  pins pooled globally), a SERIAL bug.  Nodes already move between workers
  at every barrier through the global queue, safely, because
  `resetGlobalDomain` first makes every worker's global-domain copy
  identical.  The real hazard of a mid-plunge move is that those copies
  DIVERGE between barriers while a queued node's reduced change stack is
  differential against the donor's copy (`HighsMipSolver.cpp`, the
  `resetGlobalDomain` comment, now removed with the mode).  That is a synchronisation
  gap -- publish the donor's global-domain delta with the node, or keep one
  shared monotone global domain -- not a property of node transfer.
* **`-j >= 2` measurements before 2026-09-21 are confounded** by two
  defects fixed that day (see `solver_options.md`, `-j` row): the SD root
  aggregate's EF row was silently dropped and λ-cleanup silently failed on
  every `-j >= 2` run (aux `Highs` instances pinned `threads=1`), and the
  root PADM portfolio ran to the wall limit whenever greedy had not yet
  produced a point.

# Parallel tree search — narratives moved from highs/mip (staging)

## Sticky per-worker subtree mode -- DELETED 2026-09-22

`HBS_TREE_SUBTREE=1` / `HBS_TREE_PLUNGE` (sticky per-worker queues, steal
from the global pool when idle, per-worker best-bound cadence,
`aggregateLowerBound()`, `anyWorkRemaining()`) is gone.  Record:

* The mode was unreachable from `highs-bilevel` from 2026-09-11 until the
  `--parallel-tree` flag (2026-09-21), so its "+5-16% nodes/s, ~2x scaling on
  2 workers" claim was never reproduced through a live route.
* Re-measured 2026-09-22 with the flag (`-j 4 --parallel-tree`, seeds 1-2):
  on OR10x250-0.50_1.dat-50 it **livelocked** -- from 37 s on the node
  counter climbed to 3.1M while LP iterations (174132), the open-node count
  (522) and both bounds stayed frozen until the 400 s limit; the serial
  solve takes 40k nodes / 32 s.  Combined with defer-off and 4 workers the
  same run reached 2.1M nodes at the limit.  On OR30x250 (120 s limit) its
  node rate was 1.33x serial against 1.42x for plain plunge mode with the
  deferred start off.  On enigma-0.5 it matched plunge mode.
* The `anyWorkRemaining()` loop test it put on the shared path is reverted
  to upstream's `!nodequeue.empty()`.

The idea it stood for -- keep a worker on its own subtree so the warm basis
survives -- is not wrong (cold installs cost 1.3-2.6x the LP iterations per
node, measured 2026-09-22 with `HBS_PLUNGE=1`), but it belongs in a design
without the per-plunge global barrier, not bolted onto it.

## Work stealing: the corrected account

The deleted contract said moving a mid-search node between workers "leaks the
donor subtree's local dual/complementarity proofs into the global domain"
and cited a wrong-optimal result.  The cited failure is `0ae763f49`, a
SERIAL bug (dual proofs built under node-local row pins pooled globally),
since guarded by `rowBoundsLocallyModified`.  Nodes already move between
workers through the global queue at every barrier.  The real requirement for
any transfer is that every fact in every worker's global-domain copy is
globally cutoff-valid; then two copies that differ decode a moved node into
a subproblem that is larger or smaller by a region containing no improving
solution -- wasted work at worst, never a lost optimum.

## Deferred parallelization (from HighsMipSolver.cpp, run)

Stay serial (one worker, full plunges) until the instance proves it is long
enough to be worth parallelizing -- parallel tree search loses on instances
that finish in ~a second (setup + speculation + cut fragmentation never
amortize), and staying serial also lets the cut-usefulness detector settle
before workers spin up. Deferral is a PAIR-model tuning (short bilevel
instances lose on worker setup); plain MIPs keep the upstream behaviour of
ramping immediately.


## Plunge length / barrier interval adaptivity (from HighsMipSolver.cpp, run)

The barrier interval (= plunge length) governs how often worker cuts publish
to the global pool. Short plunge = fresher shared cuts, a big win ONLY when
the cuts help; on general* (cuts net-negative) it just adds search-order
frontier churn. It is adapted to the cut-usefulness detector (cutuse_phase_
== 1 means cuts are confirmed helpful on this instance -- reliable, unlike
globalize_phase_): short plunge (15) only then, and only in parallel (serial
keeps 100 to avoid changing its search).

## Measured cost structure of the plunge/barrier design (2026-09-22)

Sequential campaign, 4 seeds, 4 performance cores, `-j 4 --parallel-tree`
(5 workers), against solo serial:

| instance | tree growth (simulated concurrency / serial) | node-rate ratio | B&B speedup |
|---|---|---|---|
| kp500 | 1.00 | 1.51 | 1.51 |
| enigma | 1.01 | 1.23 | 1.22 |
| or10x250 | 1.04 | 1.44 | 1.38 |
| or30x250 (TL) | 0.91 | 1.36 | -- |

Hardware ceiling from four concurrent independent serial solves: 3.4x
(enigma), 3.8x (or10x250), 4.0x (or30x250).  Tree growth is 1.0, so the
whole loss is node rate.  Even with the deferred start off the busiest
worker is inside node processing for only 40-46% of the B&B wall
(or10x250: 8.8 s of 21 s; or30x250: 54 s of 118 s): the rest is the main
thread's serial barrier -- spill, pool/domain sync, prune of the open
frontier, per-worker domain reset, refill.  Cold re-installs add 1.0-1.6x
LP iterations per node.  Seed racing is dead on the enumeration class
(median/min wall over 4 seeds 1.00-1.24).  Per-seed node counts of the real
parallel run and of `mip_search_simulate_concurrency=true` are identical, so
the simulated mode is a valid deterministic tree-growth instrument.
