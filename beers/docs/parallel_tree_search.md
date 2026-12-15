# Parallel tree search

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## The asynchronous loop (2026-09-22, pair models)

Engaged at `-j N >= 2` (option `bilevel_parallel_tree`, on by default) on a model with complementarity pairs
(with integer columns too since 2026-11-27, when the interim serial-tree rule
for them was deleted, see "Tree restarts in the asynchronous tree" below);
models whose presolved form has no pairs keep upstream's barrier loop
(since 2026-12-10 the exact strong-duality rows keep the pairs, so the
models they binarize run the asynchronous tree too; a bilevel model
reaches the barrier loop only when the presolve resolves every pair and
integer columns remain).  Until 2026-11-30
`-o mip_search_simulate_concurrency=true` also sent pair models
through the barrier loop (with a 2 s / 5000-node deferred ramp, a worker cap
of threads + 1 and 15-node plunges once the cut-use detector confirmed
cuts); that role is removed, and the option keeps only its upstream meaning
for models without pairs.  Code: `TreeSearchDriver::run` (`beers/mip/TreeSearchDriver.cpp`:
workers, per-node steps, sync primitives, restart vote and the barrier loop;
the driver hands a pair model's tree to the async loop, the class
`AsyncTreeSearch` in `beers/mip/AsyncTreeSearch.cpp`, whose header states
which thread uses each of its members; `HighsMipSolver::run` only
constructs the driver), plus `async_upper_limit_` / `publishAsyncLimits` in
`HighsMipSolverData`, the publish in `HighsMipWorker::addIncumbent`, and the
`min` in `HighsSearch::getUpperLimit` / `getOptimalityLimit`.

**What is shared, and how often.**

| tier | what | mechanism |
|---|---|---|
| every node, lock-free | the incumbent OBJECTIVE (upper limit, optimality limit) | the accepting worker CAS-mins two atomics the moment its `addIncumbent` accepts a point that `complementarityFeasible` (the serial acceptance's test) also passes; every worker's `getUpperLimit()` returns the min of its own copy and the atomic. Inside one `HighsSearch::evaluateNode` the atomics are read once, at its start (issue #155): the node's solve cutoff, prunes, reduced-cost step and conflicts see one limit, and a publication during the evaluation reaches the worker's next node; the worker's own copy stays live, so its own incumbent tightens the rest of the evaluation at once. At every sync the atomics and all worker copies are re-based from mipdata's accepted limits (`rebaseWorkerLimits`), which also covers the restart offset re-basing |
| on demand | open nodes | each worker has a LIVE queue (`worker.nodequeue`, written by `HighsSearch` during a plunge, owner-only) and a PUBLIC queue it drains into at every plunge end; refill from the own public queue by estimate, every `bilevel_best_bound_node_interval` refills the node with the smallest lower bound over ALL public queues, idle workers steal the best-bound node of the fullest public queue.  ONE mutex for all public-queue traffic and the idle count -- a few operations per 100-node plunge |
| at a pause (rare) | the solutions themselves (serial `addIncumbent`: broadcast, root reduced-cost tightenings), cut pools, pseudocosts, worker global-domain copies (`syncGlobalDomain` up, `resetGlobalDomain` down), bounding of every public queue against the new cutoff, display, limits, the bilevel node-heuristic hook on the node points deferred since the last pause | triggered by a buffered solution or a 5 s heartbeat; workers park at their next plunge end, the main thread (worker 0) does the serial work with the parallel lock off, then releases them |
| never | conflict clauses (analysis is disabled on pair models, the pool is empty), λ-cleanup state, node estimates, reliability counters, subroot solution, dual proofs under row-active pins (subtree-valid), any private tightening of a worker's global-domain copy | -- |

**Node relaxations.** Every worker's search owns its node relaxation
([node_relaxation.md](node_relaxation.md)). A new worker clones the master's, and when the
tree goes parallel the master's recreated search clones its old one; the default's clone is
a fresh wrap of the worker's LP copy with a fresh λ-cleanup worker, so no LP is shared.

**Soundness invariant.** Every fact in a worker's global-domain copy is
globally cutoff-valid: copies receive only the master's changes (at a pause)
and propagation over globally valid cuts.  A queued node is bounds plus
branch marks *relative to the donor's copy*; installed against a copy that
differs by such facts it decodes to a subproblem that is larger or smaller
by a region containing no improving solution -- wasted work at worst, never
a lost optimum.  Pauses re-equalise the copies.  Next to the SD capacity
cut, whose bound holds only at a representative follower dual, the same
invariant carries over: every channel between workers is listed and proven
in [sd_capacity_bound.md](sd_capacity_bound.md), "The parallel tree next to
the capacity cut (#434)".

**Frontier gate.** The workers spawn only once the serial search has
opened 8 nodes per thread; until then the
run IS the `-j 1` run.  Without it, trees the serial search closes in
100-400 nodes by finding one incumbent early grew 1.6-2.7x under four
workers diving elsewhere (xuLarge1000-1: 4.6 s -> 6.1 s).  With it xu1000
stays serial (100 nodes, 1.05x) and the wide trees arm within their first
plunges (kp500 at node 223 of 9800, enigma at 307 of 35k).  Gated sweep,
same binary and identical root as `-j 1`, B&B seconds, medians over 4
seeds (2 at `-j 2`): kp500 7.15 / 3.85 / 2.42 (2.96x), assig 1.85 / 0.94 /
0.59 (3.14x), enigma 4.18 / 2.81 / 1.43 (2.94x), or10x250 32.9 / 16.9 /
9.93 (3.31x), air04 5.74 / 5.38 / 4.22 (1.36x, erratic across seeds),
xu1000 4.62 / 4.32 / 4.41 (1.05x); or30x250 at 120 s 3.2x the nodes, dual
61747 -> 64202.

**Frontier-dependent operations are forbidden on the global queue.**
`HighsNodeQueue::pruneInfeasibleNodes` lifts a column bound into the
global domain when every queued node shares it -- valid only over the
complete frontier, which in this mode lives in the per-worker public
queues.  The pause once called it (through `applyBackgroundProbeResults`)
on the leftover global queue and lifted `col 261 ub := 0.044` against an
optimal value of 1 on OR10x250-0.50_1.dat-50 with background-only probing:
wrong optima on three instances (2026-09-22, fixed the same day; caught by
the HighsDebugSol assert build with the serial optimum as debug solution).
Anything that reasons over "all open nodes" must aggregate over the public
queues or not run at all in this mode.

**Memory accounting of the frontier** (issue #188).  The open nodes of
this loop live in the workers' live and public queues, which the main queue's
accounting does not see.  For the loop's duration every worker queue is
attached to one shared tally in `HighsMipSolverData`
(`HighsNodeQueue::SharedTally`): after each change a queue adds the change of
its storage estimate and of its footprint to the tally, one relaxed atomic add
each, by the thread that owns the queue at that moment (the worker for its
live queue, the holder of the public-queue mutex for a public queue).  The
tree memory limit (`bilevel_max_tree_memory`) adds the tally to the main queue's
estimate: `HighsSearch::checkLocalLimits` compares the tally plus the LP
solver state recounted at the last pause with the limit, a worker that sees
it reached latches the stop and leaves at its next limit check, and
`memoryStop` on the main thread then sets `Memory limit reached` and prints
the one-thread warning, also when the stacks the workers dropped at the stop
brought the estimate back below the limit.  The free-memory floor
(`bilevel_min_free_memory`) is tested by every worker at each pass of its loop,
after each plunge and at each idle poll
(`HighsMipSolverData::freeMemoryFloorReached`): worker 0 runs the pauses,
where `memoryStop` tests it, but does not pause while it runs a
guessed-cutoff sub-MIP call, and sub-MIPs do not test it.  A worker that
sees available memory below the floor latches the reading and stops the
tree, which ends a running call through the tree's stop flag; `memoryStop`
then sets the status and prints the warning.  One reading per 0.25 s of
solve time over all callers (a compare-exchange on the next reading time
picks the reader); between readings a test is one clock read.  At a limit
stop the frontier
stays in the public queues; the solving report's `Open nodes` line adds their
footprint (and the dropped stacks as nodes without storage) to the main
queue's, and its peak is the largest tally seen.  The handed-over nodes are
stored unshared (`HighsNodeQueue::emplaceNode` gives each public node a
parentless chain of its whole reduced stack), so per open node they hold
several times what the one-thread queue holds on a deep pair tree.

**Termination** is exact: a worker that finds nothing to pop or steal marks
itself idle under the same mutex; when every worker inside the loop is idle
and every public queue is empty the tree is exhausted (nothing can be pushed
by an idle worker).  The count is of the workers that have entered the loop,
not of `k`: workers 1..k-1 are scheduler tasks, and the main thread runs
worker 0 instead of joining them, so a task the scheduler never hands to a
thread stays queued until the final `taskWait`.  HiGHS hands a pushed task to
an idle thread only if the push finds that thread on the sleeper stack; a
thread that is not on it yet (just started, or between its last failed steal
and going to sleep) misses the push and then sleeps with the task still
queued, and nothing but a later push or the spawner's own sync delivers
it.  Waiting for all `k` let such a run, under CPU oversubscription, poll
with the tree finished until its time limit (issue #151).  A worker that has
not entered holds no node; one that enters after the stop leaves at once.  A
stop request (time limit, infeasible domain) makes workers leave at their
next plunge end; the pause waits for `parked >= running`, which also counts
only entered workers.

**Worker start.**  The loop makes that later push itself (issue #189):
until every spawned worker has entered, worker 0 pushes an empty task at the
top of each pass of its loop (once per plunge, or per 200 µs poll while it
is idle) and joins it at once.  The push hands the oldest queued task -- a
worker task, since the empty task is the newest -- to every thread on the
sleeper stack by then.  A thread that missed the spawn's push therefore
picks its worker up within one worker-0 plunge of going to sleep; without
this, worker 0 ran the whole tree alone (`steals=0`, `w1=0s` in the `-V`
lines) in about 1 % of two-thread runs under threefold CPU
oversubscription on the HiGHS 1.16 line (rarer on 1.15).  Only a tree that ends
before the thread goes to sleep, or a thread that is busy with another task
for the whole tree, still leaves a worker unstarted; the count of entered
workers keeps such a tree's end exact.  Once all workers have entered the
check is one atomic load per pass.

**Not in this mode:** determinism (who steals what depends on timing --
measure with several seeds; so does where a tree restart fires, next
paragraph and "Tree restarts in the asynchronous tree" below).  The heuristic
hook's node call point does not run inside a dive either: the points are
deferred to the next pause (next section).  Nor does the pure-pair
incumbent restart (`bilevel_pair_restarts`, serial tree only, its
single-worker pre-phase included; measured mixed here, measured_negatives.md),
so a pure-pair model never restarts in this mode.  A model with pairs and
integer columns restarts through the stock huge-tree vote and through the
incumbent trigger of `bilevel_mixed_pair_restarts`, checked in the
pre-phase and at each pause ("Tree restarts in the asynchronous tree"
below).

**The node-heuristic hook (issue #102, 2026-11-26).**  The hook (node PADM,
user `kNode` heuristics) is main-thread-only: it reads and writes the shared
solver data, and its incumbents must enter through the serial `addIncumbent`.
With more than one worker every dive -- worker 0's included -- runs under the
parallel lock, in this loop and in the barrier loop.  Until 2026-11-26
`possiblyQueryExternalSolutionAtNode` simply returned under the lock, and the
lock-off main-thread calls (this loop's pause, the top of each barrier-loop
round) use the `BeforeDive` origin, which the dispatcher does not map to a
hook call point: the hook saw node points only in the serial pre-phase.
`enigma-0.500000` (`BEERS_NODE_HEUR_START=0`, `-t 30`): 427 node calls at
`-j 1`, 1 at `-j 2`; `rndgraph-80_3-3-3_002` (barrier loop): 13 against 0.

Now the cadence (the node query frequency, `Highs::setMipNodeQueryFrequency`, every K-th evaluated open node)
counts the open nodes of ALL workers, as one tree.  A worker that hits it
under the lock copies its own node LP point and depth (a heuristic dive: its
own LP's column values; the serial search publishes the master LP's point
there, which differs only for a RENS/RINS dive on a copy of the LP)
into a queue in `HighsMipSolverData` (one mutex, taken once per K nodes,
after the copy), and the main thread replays the queue, newest first,
through the ordinary `Dive` origin (`runDeferredNodeQueries`): at every
pause of this loop, right after the buffered solutions (the hook's
objective cut is then the synced incumbent, and an incumbent it finds is
bounded into the public queues and broadcast in the same pause), and at the
top of every barrier-loop round.  The hook's own gates -- warm-up, the
publication cadence, pools, backoff, dry streak -- decide what runs, as at
`-j 1`; a candidate is certified and accepted serially.  Without a hook
installed (a plain user solution callback) nothing changed: the node query
is skipped under the lock.

**Bound on the work per sync.**  Each replayed point costs a full
`undoPrimal` and a hook entry before the hook's gates can refuse it, and
every worker waits meanwhile.  So the queue keeps only the NEWEST 16 points
(`kMaxDeferredNodeQueries`; fewer when 16 would exceed 2^22 doubles,
`kMaxDeferredNodeDoubles`: one point above 4M columns); an arriving point
evicts the oldest, which is the stalest anyway.  One sync therefore replays
at most 16 points, and never more than the cadence hits since the previous
sync: per evaluated node the parallel path never makes more hook calls than
`-j 1`, and per sync at most 16 whatever the worker count or the pause
interval.  The first version kept 1024 points: enigma-0.500000 `-j 4` at
cadence 1 replayed 15360 points in 15 full queues (review under TSan).
Measured counts, before (1024 points) and after (16):
| run (`BEERS_NODE_HEUR_START=0`, `-j 4`) | node calls | replayed | syncs | largest replay of one sync | node-PADM runs |
|---|---|---|---|---|---|
| enigma-0.500000, cadence 1, `-t 30`: before | 1090 | 1024 | 1 pause | 1024 | 8 |
| same, after | 82 | 16 | 1 | 16 | 8 |
| OR30x250-0.25_9.dat-0, `-t 60`: before | 441 | 438 | 8 pauses | ~55 on average | 10 |
| same, after | 115 | 112 | 7 | 16 | 9 |

(Four runs at once on the reference machine, beside a build: counts, not timings.  The
OR30x250 runs found 4 and 2 improving incumbents through node PADM; one run
each, so that difference is not a measurement.)

**What is never replayed.**  Points still queued when the tree ends: the
async loop's last pause interval, and in the barrier loop the points of the
last round before the loop exits (a limit, or the queue running empty).
A limit reached during a replay ends it (`discarded`), and a restart
discards the queue (other column space).  `-V` prints `[node-hook] deferred
node points: buffered= evicted= replayed= discarded= unreplayed= syncs=
max-per-sync=` (`buffered` = the sum of the other four); ctest
`beers_node_hook_parallel_async`.

*The barrier loop's replay.*  The loop is chosen from the pairs of the
PRESOLVED model (`TreeSearchDriver`), and the hook is installed whether or
not pairs remain.  A bilevel model that uses it needs all of: at least two
threads, a node heuristic installed, integer columns, and no pair left
after presolve.  From 2026-12-10 (the exact strong-duality rows keep the
pairs) until issue #104 no bilevel model of the test instances had that
shape: under `-r mip-lp` a leader with integer columns got no node
heuristic.  Since issue #104 it does, and a leader with integer columns
over a lower level that the bilevel presolve resolves completely reaches
the loop.  The case uses a constructed model,
`synthetic/synth_barrier_mkp`: 70 binary leader columns in five correlated
knapsack rows over a follower without rows (a scan of the 434 curated
instances under `-r mip-lp`, 8 s each, found no pair-free presolved model
with a tree small enough for a test).  ctest
`beers_node_hook_parallel_barrier` runs it at `-j 2` with the root
heuristics off (root PADM's MIP first block is the whole leader problem
there and closes the root) under a 2000-node limit and requires the
barrier loop, at least three syncs and at least 32 replayed points, with
a `-j 1` control (measured: 6 syncs, 82 replayed).

What the hook sees: the node point of whichever worker hit the cadence, up
to one pause interval old (its node may have branched or been pruned since:
a warm start only).  The pauses come with a buffered worker solution or the
5 s wall heartbeat, so an asynchronous tree that ends before its first
pause replays nothing (2AP05-6 at `-j 2`: 207 points deferred, 0
replayed).  Kept as a known limit: an early pause would have to fall after
the hook's warm-up, which only the hook knows (`BEERS_NODE_HEUR_START`, 5 s
by default, in ticks of the master's LP under work budgets), and with the
default warm-up the hook skips such short trees at `-j 1` as well (enigma
and 2AP05-6: 0 node-PADM runs at `-j 1`).

Rejected: mapping `BeforeDive` to the node call point at the pause.  There
is no node LP point at a pause (the master LP holds worker 0's last
relaxation), it gives one call per pause instead of one per K nodes, and in
the barrier loop it would fire at every round top regardless of the
cadence.  Rejected: requesting a pause whenever points are queued.  It would
reproduce the serial latency but turn the rare pause into a per-K-nodes
barrier on every pair model with node PADM on (the default), during the
warm-up too, when the hook skips every call.  Rejected: running the hook on
the worker that hit the cadence -- not thread-safe against the shared data,
and its incumbents would bypass the serial acceptance.  Not done: asking
the hook whether it would act before paying the postsolve.  Its backoff
counts every published point, so a query would have to replicate (and
advance) the gate state of node PADM and of every user `kNode` heuristic;
the 16-point cap bounds the same work without a second copy of the gates.

**Tree restarts in the asynchronous tree (issue #82, 2026-11-27).**  The
serial tree restarts through two triggers: the stock huge-tree vote
(`checkRestart`, after every round; only on models with integer columns,
since `restartAllowed()` is false on a pure-pair model) and the pure-pair
incumbent trigger (`pairIncumbentRestartDue`, `bilevel_pair_restarts`).
Until this date the asynchronous tree had neither, outside the stock vote
of its single-worker pre-phase.

*What the asynchronous tree lacked, per relaxation.*  Under `-r lp-lp` every
model with pairs is pure-pair (until 2026-12-10 a model the exact SD row
binarized had no pairs left and ran the barrier loop, restarts included;
it now keeps its pairs and is a model with integer columns in the
asynchronous tree): the stock vote and
the root restarts never fire there, and the incumbent trigger is the only
restart the asynchronous tree lacked.  In the 434-instance `-j 1` run of
2026-11-19 (`pr61-434-300`) it fired on 7 instances, 6 of them at the time
limit (cmflsp50-24-8-8_0_100, drayage-25-23_0_100, mod010-0.500000,
nw04-0.100000, opm2-z10-s4_0_100, opm2-z7-s2_0_100), l152lav-0.500000 solved
in 228 s; a 40-instance sample at 60 s found it on 6 (eilB101_0_100 solved,
the others at the limit) and no other tree or root restart.  Enabling it in
the asynchronous tree measured mixed (measured_negatives.md), so it stays
off there.  Under the internal `-r mip-lp` (pairs and integer columns) the
stock vote is what the serial tree solves with: reproduced with
`--parallel-tree` at 60 s, K5050W12.KNP 0.69 s at `-j 1` and unsolved at
`-j 2` / `-j 4`; OR30x100-0.75_4.dat-0 3.6 s and unsolved;
weish10.dat-100 1.4 s against 14.9 / 9.2 s; plusBCPIns_8_7_1 3.5 s against
21.1 / 11.3 s.

Design (`AsyncTreeSearch`, the asynchronous loop; only on a model
where `restartAllowed()` holds when the loop starts -- it never turns true
later -- so on a pure-pair model the loop is unchanged):

1. *Vote.*  Worker 0 (the main thread) casts the stock vote after each of
   its plunges, with the master worker as voter: its own statistics are
   flushed by then, and `mipdata`'s node, leaf and tree-weight totals
   (which every worker flushes at its plunge end under `stats_mx`) are read
   under the same lock.  The fixing rate is the one cached at the last
   pause: `percentageInactiveIntegers()` reads the master domain and the
   integer column set, which only a pause changes.  A vote weighs one per
   100 nodes of all workers since the previous vote: the serial tree votes
   about once per 100 nodes, and the huge-tree threshold grows with the leaf
   count (`10 + leaves / 1000` votes, times `1.5^restarts`), so at one vote
   per worker-0 plunge it fell behind by the worker count.  Measured with
   weight 1: plusBCPIns_8_7_1 `-j 4 --parallel-tree` restarted once and
   then ran 250k nodes without a second restart (the serial tree restarts 3
   times and solves in 3.5 s).
2. *Pause.*  A restart verdict asks for a pause.  The pause syncs as always
   (solutions, the hook's deferred points, pools, domains, bounding of the
   public queues, limits) and then casts the vote again with the same
   weight on the synced state: an incumbent the pause accepted can retract
   it.  Nothing restarts when a limit fired, the tree is exhausted or a
   worker abandoned nodes.
3. *Stop.*  A confirmed restart sets the stop flag before the parked
   workers are released, so they leave their loops without another plunge;
   worker 0 leaves after the pause.  `tg.taskWait()` joins them; from then
   on nothing touches worker state.  The buffered solutions are collected
   (`syncSolutions`, still in the old presolved space; the incumbent itself
   is kept in the original space), the public queues are cleared (the
   serial restart discards the global queue the same way), the open-node
   display override is reset, and `performRestart()` runs.
4. *Restart.*  `run()` returns true and `HighsMipSolver::run` takes the
   existing path: root evaluation (root restarts included), a new driver,
   whose constructor destroys the old workers (`destroyOldWorkers`, as after
   a barrier-loop restart) and re-bases the lock-free incumbent limits, the
   serial pre-phase, the frontier gate, a new fan-out.
   `TreeSearchDriver::performRestart` switches the lock-free limits off
   (and to +inf) before the re-presolve, on every restart path: they are in
   the old presolved space, and nothing after the restart may prune against
   them before the next driver re-bases them.  The heuristic hook's deferred
   node points are discarded in `runSetup` (`discarded=` in the
   `[node-hook]` line); the heartbeat timer and every other piece of async
   state live in the loop's own scope.

*The incumbent trigger of a model with integer columns* (issue #192).
Under `bilevel_mixed_pair_restarts` the asynchronous tree also restarts
through `pairIncumbentRestartDue`, checked against the incumbent and dual
bound at tree start, as in the serial tree.  It is checked in the
single-worker pre-phase, which runs the serial round loop, and at each
pause, after the stock vote.  At a pause it decides on the incumbent the
pause synced and the public queues bounded against it: when the
external-solution query after the bounding improves the incumbent, the
trigger waits for the next pause (a buffered solution or the 5 s heartbeat
brings one), so the restart never fires on a frontier that was not
bounded against the incumbent that fired it.  A trigger that fires sets the restart and stop
flags like a confirmed vote, and steps 3 and 4 follow.  Nothing fires
when a limit fired, the tree is exhausted or a worker abandoned nodes.
The trigger passes the stall flag that blocks the stock vote after a
byte-identical rebuild, so a model whose rebuilds came back unchanged
still restarts once the tree finds a far better incumbent (weish11.dat-50
under `-r mip-lp -j 4` otherwise stays on the weak model for millions of
nodes), provided the incumbent's cutoff decides something.  That check
runs at the pause on the main thread, with the other workers parked: one
complementarity probe pass on a copy of the global domain, whose column
decisions enter the master domain when the tree is kept (the workers'
copies are reset again before they resume), and a pass that proves the
incumbent optimal ends the tree like an infeasible domain
([restart_policy.md](restart_policy.md), issue #271).  Its log line says
`at a pause`.  Pure-pair models stay without it here (rejected list below).
ctest `beers_interKP-400-100-5-5_miplp_j4_incumbent_restart`.

*The guessed-cutoff sub-MIP's restart request* (`bilevel_guessed_cutoff_submip`,
[heuristics.md](heuristics.md#mip-lp-heuristics-issue-104), issue #275).
The asynchronous tree serves it at the same two places, the single-worker
pre-phase and each pause, also when `bilevel_mixed_pair_restarts` is off.
A worker's point stays in that worker's bound until a pause syncs it; the
request is served once the synced incumbent has reached the point's
objective, so a point the serial acceptance rejects never restarts the
tree.  The sub-MIP itself runs inline on worker 0 only.  Worker 0 runs
the pauses, so no pause waits for a call and the other workers keep
plunging while it runs; a call on another worker would park every other
worker at the next pause until the call returned (the pause waits for
each worker to leave its plunge).  Worker 0 alone also writes the
schedule, the miss state that sizes each call and the refuted guess
that sets the lower end of the next guess.  The sub-MIP watches
the tree's stop flag (`tree_stop`, inherited by its own sub-MIPs): when
the other workers end the tree (an infeasible global domain, or a node,
leaf, time, memory or objective-target limit, the free-memory floor
included), no call starts and a
running call ends at the sub-MIP's next limit check; its presolve
(`HPresolve::checkTimeLimit` and the probing loop) and its
complementarity root probe (`probePass`) poll the flag as well, so a
stop that comes during them ends the call within a few milliseconds
(issue #325; ctest `beers_floor_during_submip_root`).  The restart
request was checked to be set and served at `-j 4` (K5050W15.KNP and
weish11.dat-50), and a `-j 4` seed panel measures the option on against
off ([heuristics.md](heuristics.md#mip-lp-heuristics-issue-104)).

`-V` marks a tree that ended in a restart: `[async-tree] workers=... restart`.
The serial tree and the barrier loop are unchanged: on 16 instances at
`-j 1` (11 `-r lp-lp`, 5 `-r mip-lp`; restarts on 7 of them) status, bounds,
nodes and LP iterations equal those of `main`, and so do three barrier-loop
runs (`mip_search_simulate_concurrency` on pair models, a role removed on
2026-11-30; one with 3 restarts).

Measured (the reference machine, one solver process at a time, 300 s limit, seeds 1-3,
`main` against this change; median time in seconds over the 3 seeds, all
solved unless marked; serial = this change with the serial tree, the
default for these models until the interim rule below was deleted):

| instance (`-r mip-lp`) | `-j 2` main | `-j 2` new | `-j 2` serial | `-j 4` main | `-j 4` new | `-j 4` serial |
|---|---|---|---|---|---|---|
| K5050W12.KNP | 0/3 | 3.21 | 2.58 | 241 | 1.63 | 2.58 |
| OR30x100-0.75_4.dat-0 | 0/3 | 1.62 | 3.24 | 0/3 | 1.20 | 3.23 |
| weish10.dat-100 | 14.0 | 1.31 | 1.46 | 8.02 | 1.02 | 1.46 |
| plusBCPIns_8_7_1 | 18.3 | 2.20 | 32.0 | 9.01 | 8.88 | 32.1 |
| 2AP05-6 | 8.07 | 8.48 | 20.2 | 4.15 | 4.45 | 20.2 |
| general20-20-20-20-20-2 | 14.0 | 9.49 | 15.5 | 8.24 | 7.14 | 15.5 |
| hp1.dat-100 (no restart) | 0.89 | 0.63 | 0.86 | 0.48 | 0.49 | 0.86 |

The spread over seeds is wide (K5050W12 new 1.0-10.4 s at `-j 2`, serial
1.5-37.5 s; plusBCPIns new 1.8-17.9 s at `-j 2`, 1.6-11.4 s at `-j 4`).
Under `-r lp-lp` the change is inert by construction (no stock vote on a
pure-pair model); the panel's 14 `-r lp-lp` instances measured the
incumbent-trigger prototype instead (measured_negatives.md).

Rejected:
* *Votes from every worker* (the barrier loop's per-worker votes with its
  25% forcing rule): the vote state would be written from k threads, and the
  rule assumes voters that finished a round together.  One voter on the
  joint statistics needs no new shared state.
* *Voting at pauses only:* pauses come with solutions or the 5 s heartbeat,
  so a stalled tree (no incumbents, the case the vote exists for) would vote
  every 5 s instead of every 100 nodes.
* *Keeping the frontier across the restart:* a queued node is a domain
  change stack over the old presolved columns; the serial restart discards
  its tree for the same reason.
* *The pure-pair incumbent trigger in this loop* (its pre-phase and its
  pauses): measured mixed, measured_negatives.md.

ctest `beers_async_tree_restart_stock` (K5050W12.KNP, `-r mip-lp -j 2`,
the parallel tree by default: at least one asynchronous tree must end in a restart and
the run must find the `-j 1` optimum; control: `mip_allow_restart=false`
fans out and never restarts).  30 runs on the reference machine, 15 of them three at a
time: 30 passed, every run restarted the asynchronous tree at least twice.
ctest `beers_node_relaxation_seam_restart_parallel` runs the same instance
at two threads through the node-relaxation seam with every handicap of the
test-only relaxation (node_relaxation.md, section 8).

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

**Deleted 2026-11-27: the interim serial tree for pairs with integer
columns** (2026-11-23 to 2026-11-27, issue #82).  While the asynchronous tree
had no restarts, a model with complementarity pairs AND integer columns (in
practice `-r mip-lp`) kept one worker at any `-j` by default
(`TreeSearchDriver::serialTreeReason`, latched in `runSetup`), and only
a run that named the parallel tree (`--parallel-tree`, `-o
bilevel_parallel_tree=on`, a raw `parallel=on`, passed to the MIP solver by
`Highs::setBilevelParallelTreeRequest`) got the asynchronous tree there.  The
banner printed `parallel; serial with pairs and integer columns (the
parallel tree has no restarts yet)` and the Branch-and-bound block `Tree
search  serial: pairs and integer columns`.  With the restarts above, the
asynchronous tree beat that serial tree on every measured instance where
the two differ (table above: the serial column), and on a 40-instance
`-r mip-lp` sweep (the 60 s sample of 2026-11-27, `-j 4`, seeds 1-2, 60 s,
one solver process at a time): 30 solved runs against 28 (bmilplib_360_4
twice in 36.7 s, unsolved at 60 s in the serial tree), every instance
solved by both no slower in the asynchronous tree (2AP05-22 3.2 against
13.3 s, general20-20-20-20-20-8 14.3 against 36.5 s, plusBCPIns_8_7_1 5.0
against 19.3 s, xuLarge500-4 33.4 against 49.1 s; equal on the instances
without restarts), and at the time limit a better or equal dual bound on
every instance except mine-90-10_0_100 (one seed each way) -- interKP-500-
100-4-3 5956 / 5964 against 4212 / 4212, general30-30-20-20-20-9 and
l152lav-0.500000 better on both seeds.  So the rule and the request
plumbing are gone: a model with pairs and integer columns gets the
asynchronous tree at `-j >= 2` like every pair model, `--serial-tree` keeps
the serial tree, `--parallel-tree` names the default.  eilB101_0_100 under
`-r mip-lp -j 4` crashed (SIGSEGV in the root evaluation after a restart)
in both arms and on `main` 9e4f19843b with the serial tree: not this
change, not resolved here.

**Measured** (4 P-cores, `-j 4`, B&B seconds; serial = 4-seed campaign
median; barrier = the pre-2026-09-22 loop on the same binary):

| instance | serial | barrier | async | async speedup |
|---|---|---|---|---|
| kp500 | 6.97 | 4.62 | 2.29 | 3.0x |
| enigma | 4.17 | 3.42 | 1.47 | 2.8x |
| assig | 1.81 | 1.67 | 0.45 | 4.0x |
| or10x250 | 31.8 | 23.0 | 8.24 | 3.9x |
| or30x250 (120 s) | 139k nodes, dual 62049 | 188k, 62626 | 458k, 64687 | 3.3x nodes |

Worker busy fraction 99.6-100% on or30x250 (barrier: 46%).  Hardware
ceiling from four concurrent serial solves: 3.4x / 3.8x / 4.0x.  A
per-queue best-bound cadence was tried first: same node rate, or30x250 dual
62427 instead of 64687 -- the global minimum sat unprocessed in one queue.

## Checking for data races (ThreadSanitizer)

A separate build directory, configured with the repository's sanitizer
switch (`RelWithDebInfo` adds `-fsanitize=thread,undefined`):

```bash
cmake -S . -B build-tsan -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="-O1 -g" \
  -DCMAKE_C_FLAGS_RELWITHDEBINFO="-O1 -g" \
  -DDEBUG_MEMORY=Thread -DBUILD_BEERS=ON -DBUILD_TESTING=ON
cmake --build build-tsan -j 4
export TSAN_OPTIONS="suppressions=$PWD/beers/check/tsan.supp \
  log_path=/tmp/tsan halt_on_error=0 history_size=7 suppress_equal_addresses=0"
```

The runs of issue #130, each at `-j 4`, cover the root LP race, the PADM
lanes, the asynchronous tree and its restarts:

```bash
C=<bobilib>/collection/interdiction
build-tsan/bin/beers-test-node-relaxation-seam child kkt default \
  $C/multidimensional-knapsack-interdiction/imkp/hp1.dat-100 mip-lp 4
BEERS_ALLOW_MIP_LP=1 build-tsan/bin/beers -r mip-lp -j 4 --parallel-tree \
  -i $C/generalized-interdiction/generalized/general20-20-20-20-20-8
build-tsan/bin/beers -r lp-lp -j 4 --parallel-tree \
  -i $C/knapsack-interdiction/cclw/interdiction40-2
BEERS_ALLOW_MIP_LP=1 build-tsan/bin/beers -r mip-lp -j 4 --parallel-tree \
  -i $C/knapsack-interdiction/inter-kp/K5050W12.KNP     # restarts the async tree
```

A clean run writes no `/tmp/tsan.<pid>` file; the exit code is 66 when
TSan reported anything.  `history_size=7` keeps the stack of the earlier
access (the default often prints "failed to restore the stack"), and
`suppress_equal_addresses=0` reports every reader of a raced variable, not
only the first.  `beers/check/tsan.supp` holds one toolchain false
positive with its evidence: UBSan's vptr check calls `pipe()` inside the
sanitizer runtime.  As of issue #130 the four runs above report nothing
with it.  In a `DEBUG_MEMORY=Thread` build `ctest -R beers_tsan_smoke`
runs the K5050W12.KNP command with the suppression file and a node limit
(`mip_max_nodes=8000`: the tree at `-j 4` has a long tail under the
sanitizer) through `beers/check/check_tsan_smoke.py`, with
`halt_on_error=1:exitcode=66`.  The test passes only if all three hold:
the exit code is 0 or 8 (8 = node limit, `Solution limit reached`), the
status line reads `Optimal` or `Solution limit reached`, and no line of
stdout or stderr names `ThreadSanitizer`; a failure names the conditions
that failed and prints the tail of both streams.  The script stops a run
itself after 570 s, below the test's timeout of 600 s, so that a hang
leaves its log too.  Until issue #154 the
test was judged by CTest pass and fail expressions alone, and a pass
expression makes CTest ignore the exit code: a run that printed the
status line and then left with a nonzero code (66 among them) passed.
`beers_tsan_smoke_selftest` checks the judge itself in every build, on
stand-in commands with canned logs (exit 66, SIGABRT, SIGSEGV, a report
on either stream, a missing status line).

Timed condition-variable waits go through `beers::util::condVarWaitFor`
(`beers/util/CondVarWait.h`), never `wait_for` directly: libstdc++
waits on `steady_clock` with `pthread_cond_clockwait`, which gcc 11's
libtsan does not intercept, so every such wait shows up as a "double lock"
of its mutex and a race on its predicate.  The helper waits on
`system_clock` (`pthread_cond_timedwait`, intercepted) in ThreadSanitizer
builds only; release builds call `wait_for` unchanged.

## Status 2026-09-21: reachable again, and two corrections

* **Reachability.** Every mode below needs the HiGHS option `parallel=on`
  (`HighsMipSolver::getMaxNumWorkers()`), which nothing in the bilevel
  driver set after the environment passthrough for raw HiGHS options was
  culled on 2026-09-11 (`af3c2e732`).  `-j N` alone sets `threads` only.  From
  2026-09-21 a driver flag set it at `-j N` (since 2026-11-19 the option
  `bilevel_parallel_tree`, on by default at `-j >= 2` in wall mode); `--seed <n>` and
  `-o k=v` were added alongside (e.g.
  `-o mip_search_simulate_concurrency=true` runs the parallel
  round structure serially, for a deterministic tree-growth measurement; on
  pair models only until 2026-11-30).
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

# Parallel tree search — notes on the MIP-layer code

## Sticky per-worker subtree mode -- DELETED 2026-09-22

The sticky subtree mode and its plunge length (sticky per-worker queues, steal
from the global pool when idle, per-worker best-bound cadence,
`aggregateLowerBound()`, `anyWorkRemaining()`) is gone.  Record:

* The mode was unreachable from `beers` from 2026-09-11 until the
  driver flag for it (2026-09-21), so its "+5-16% nodes/s, ~2x scaling on
  2 workers" claim was never reproduced through a live route.
* Re-measured 2026-09-22 with the flag (`-j 4` with the parallel tree on, seeds 1-2):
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
node, measured 2026-09-22 with the plunge length forced to 1), but it belongs in a design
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
keeps 100 to avoid changing its search).  (History: this applied to the
barrier loop on pair models, which only `mip_search_simulate_concurrency`
reached once the asynchronous tree took pair models; the rule was removed
with that route on 2026-11-30.  The asynchronous tree plunges 100 nodes.)

## Measured cost structure of the plunge/barrier design (2026-09-22)

Sequential campaign, 4 seeds, 4 performance cores, `-j 4` with the parallel
tree on (5 workers), against solo serial:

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
the simulated mode was a valid deterministic tree-growth instrument (for
pair models until 2026-11-30, when they stopped taking the barrier loop).

## Probe policy at j >= 2: why background-only loses, measured (2026-09-22)

Question: with k tree workers, the serial-first root probe idles k-1 cores
for its whole duration (xu1000 5.3 s of 14, air04 2.6 of 11).  Why not
start the tree during the probe and drop whatever the probe later proves
redundant?  Answer from the probe-policy logs (`scratchpad/prereq/
probepol`, `-j 4` with the parallel tree on, background-only = the root probe run only in the
background with the serial root probe skipped, a mode removed 2026-09-29):

* **The pause already deletes everything the probe proves dead.**  Every
  open node gets the fixings propagated; a node whose branching contradicts
  one dies, a node whose branching is now implied continues with its
  sibling dead.  What remains is a valid partition of the fixed region,
  which the serial tree has to cover too.  There is no open node "the
  serial tree would skip".
* **No frontier damage either.**  xu1000: 94 nodes explored unfixed before
  the 353 fixings arrived (17.2 s), then ~100 more to finish -- the whole
  serial-first tree is 100 nodes.  xu800: 128 unfixed, then 104 more vs
  138 serial-first.  The frontier left at the pause is as good as a fresh
  tree; a restart-from-root would buy nothing.
* **The pre-fixing tree is worthless, and it slows the probe.**  Unfixed
  xu1000 nodes cost ~270 LP iterations each vs 31 fixed (25.4k iterations
  for 94 nodes, 3.1k for the whole serial-first tree), made zero bound
  progress and found no incumbent.  Meanwhile the probe took ~9 s in the
  background against 5.9 s serial: three tree workers on the same memory.
  So the fixings arrive later and the tree waits longer for the only input
  that matters.
* **Enumeration class: core theft, not tree damage.**  kp500 node counts
  are within seed noise (9796 vs 10366) but B&B time is 2.01 -> 2.88 s:
  the background probe re-sweeps on each of 13 incumbent improvements and
  holds a core for the whole run (2.01 x 4/3 = 2.68).  kp500 also starts
  from root bound 4211 instead of the 6282 the applied fixings give.

Consequence: the lever is a faster probe, not tree surgery.  The parallel
root probe (fixed the same day, `compl_probe.md`)
gives ~2x on 4 workers where the LP is small and ~1.05x on xu, where the
1.8M-nz LP is memory-bandwidth-bound -- exactly the class where the probe
is the largest share of wall.  On xu the honest position is that the
serial probe with idle cores is the best measured option; the remaining
lever there is making the probe itself cheaper (probe-efficiency branch),
not parallelism.

Branching does not use pseudocosts by default (rule 0 = max product
|s|*|lambda|, rules 1/2 are the pseudocost rules), so "pseudocost
pollution" by the unfixed pre-tree is not a mechanism here.

