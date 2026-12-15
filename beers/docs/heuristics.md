# Heuristics

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# User-defined heuristics (issue #3, 2026-10)

A caller can add its own primal heuristic to the bilevel solver without touching
`KktHeuristics` or the MIP search: derive from `BilevelHeuristic`
(`core/bilevel_heuristic.h`), register it with `Solver::add_heuristic` before
`solve()`, and the solver runs it at the call points its schedule names, next to the built-in
portfolio. C++ library only. A complete program is
[`examples/bilevel_user_heuristic.cpp`](../examples/bilevel_user_heuristic.cpp); the design
record (with every decision and why) is [`user_heuristics_plan.md`](internal/user_heuristics_plan.md).

```cpp
class MyHeuristic : public beers::BilevelHeuristic {
 public:
  std::string name() const override { return "my-heur"; }        // table row
  beers::HeuristicSchedule schedule() const override {
    beers::HeuristicSchedule s;
    s.call_points = beers::HeuristicCallPoint::kRoot
                    | beers::HeuristicCallPoint::kNode;
    s.root_slot = beers::RootSlot::kLast;                 // or kFirst
    s.time_cap = 2.0;            // wall s per call; 0 = 5 % of the time limit
    s.source_letter = 'K';       // tree-table Src letter (default 'E')
    return s;
  }
  void run(const beers::BilevelHeuristicContext& ctx,
           beers::BilevelCandidateSink& sink) override {
    while (!ctx.should_stop()) { /* ... */ sink.submit_leader(x); }
  }
};
solver.add_heuristic(std::make_shared<MyHeuristic>());
solver.solve(options);
```

## Where it runs

| Call point | When | Default |
|---|---|---|
| `kRoot` | inside the root heuristic pass (`RootHeuristicPass::run`) on the first root LP point, once per solve. `RootSlot::kFirst` runs **before every built-in engine** (ahead of the completion); `kLast` runs **after the alternate-seed pass and its budget check, before the PADM lanes join** (and so before DVS seeded). Several heuristics in one slot run in **registration order**. | on |
| `kRootDone` | inside the end-of-root **second** pass, which only runs when root separation moved the root point and no incumbent exists (same slots). If the first-LP call point never fired, the late first pass takes both bits. | off |
| `kRootSepaRound` | after a root separation round, while no incumbent exists, sharing the round's ONE candidate vector and ONE `inject_best` with the built-in completion lane (so neither can overwrite or disarm the other's point); skipped once the shared root pool is spent (read, never charged). Each heuristic has a cumulative sepa pool of one call cap (`time_cap`) over all rounds. | off |
| `kNode` | at published node LP points, after node PADM, on the heuristic's **own** node budget (see below): `node_freq`, `node_min_depth`, optional exponential `backoff` after two dry runs, its own warm-up `node_start`. | off |

**Node cadence.** The MIP publishes a node LP point every K-th evaluated open node
(the node query frequency, `Highs::setMipNodeQueryFrequency`). *Built-in cadence:* when the built-in node engines are on
(`padm_node_freq` > 0 with PADM or node rounding on), K = `padm_node_freq` and `node_freq`
counts those publications -- the heuristic fires on every `node_freq`-th one. *User cadence:*
otherwise the kNode user heuristics own it: K = the smallest `node_freq` among them, and
`node_freq` counts evaluated open nodes -- each heuristic fires once at least `node_freq`
nodes have passed since its last fire (so `node_freq` 3 and 6 fire every 3rd and 6th node).
Under the parallel tree with more than one worker the cadence counts the open nodes of all
workers; the workers defer their points and the main thread replays them at the next sync
(the asynchronous loop's pauses, the barrier loop's round tops), newest first. The queue keeps
the newest 16 points (fewer when 16 would exceed 2^22 doubles); an evicted or never-replayed
point does not count toward `node_freq`
([parallel_tree_search.md](parallel_tree_search.md), "The node-heuristic hook"). The cadence belongs to the
solve: `setup_root_heuristics` sets it on the KKT model, whichever hook is installed there.

**Node budget.** A user heuristic's node runs have their own cumulative pool (5 % of the B&B
budget, as node PADM) and their own backoff. They are **not** charged to or gated by the
built-ins' shared node pool (`kNodeHeurPoolFrac`, 2 %), do **not** count toward the dry-streak
kill switch (`BEERS_NODE_HEUR_DRY_MAX`), and keep running after that switch has latched the
built-in node heuristics off. Warm-up: `schedule().node_start` seconds of the solver's budget
clock (effort seconds under `BEERS_DETERMINISTIC`) before the first node fire; the default `-1`
uses the built-in warm-up `BEERS_NODE_HEUR_START` (5 s). The built-in node path is exactly as
without registrations.

`run()` is always called **serially on the MIP main thread** (also under the parallel tree,
where node hooks fire at the serial sync on the points the workers deferred). A heuristic may start threads but must join them
before it returns. `on_solve_start(ctx)` is called once per solve, at the first heuristic
call point, before any `run()` -- the place to reset per-solve state. `std::cout` carries the
solver's log at every call point, so a heuristic's own output lands in it: log to `std::cerr`.

## Budget

Each heuristic has **only its own budget**: at every call its per-call cap, `schedule().time_cap` wall seconds,
default 5 % of the B&B budget (`-t` less preparation), always clamped to the `-t` wall
deadline; at the separation rounds a cumulative pool of one cap; at nodes its own node pool. It is **never charged to the built-ins' shared pool** (`heur_spent_`), and the
pool latch never suppresses it -- a `kFirst` heuristic cannot starve the built-ins, and a
spent pool cannot silence a user heuristic. A root user heuristic is skipped only when the
round is already at the root bound or the wall deadline has passed.

The cap is cooperative: the solver cannot preempt user code, so poll
`ctx.should_stop()`. In deterministic mode, `ctx.time_left()` returns remaining
backend work seconds, not elapsed wall seconds (on the HiGHS backend an
auxiliary LP's work includes its scans, presolve and postsolve since 2026-11-16
and its model loads since the auxiliary-LP clock follow-up (also
2026-11-16);
docs/determinism.md, "Auxiliary-LP clock"). Solver LP/certification services
debit this allowance, with a fixed admission charge for zero-pivot calls; the
remaining separation/node pool is respected. `should_stop()` also checks the
global hard wall deadline. Callbacks must use deterministic own iteration limits
for computation outside those services. Single-thread, fixed-backend reproducibility assumes
the callback itself is deterministic and the global deadline does not bind.

`BEERS_DETERMINISTIC=1` selects work budgets at every thread count. Multiple
threads still enable the parallel tree/root probe/root race/PADM lanes; their
completion and injection order can change the search, so parallel runs are not
deterministic. `=0` explicitly selects wall budgets without changing the thread
count. See [determinism.md](determinism.md) for backend-local work units, limits
and the superseded historical wall-pool compromise.

The context and sink are **not thread-safe**: call services and submissions
only from the thread running `run()`. In wall mode, `follower_response` uses
the actual remaining allowance and fails immediately below 1 ms.

## Candidates

| Sink call | Input | Route |
|---|---|---|
| `submit_kkt(full)` | a full KKT vector (`ctx.num_kkt_cols()`) | certified as given. On a model with the exact strong-duality rows (`bilevel_sd_exact_row`) the vector includes their product columns, one per product of a follower dual and a leader column, appended to the model by the build: a full point must fill them (each is `(lambda_p - lo) * (1 - x_j)` or `(lambda_p - lo) * x_j` at the point, see the option's row in [solver_options.md](solver_options.md)); a point of another width is declined with a message. `submit_primal` and `submit_leader` fill them for the caller |
| `submit_primal(x, y)` | leader + follower values | the duals are completed by an LP over the dual block at the fixed primal point (every dual whose primal side is slack pinned to 0) -- independent of the certifier's pair-based dual repair -- and the completed vector is certified; a `y` that is not a follower optimum has no KKT completion and is **rejected** at once. The completion never starts at or past the `-t` deadline and its wall stop is clamped to it (in deterministic mode too, where its budget is otherwise ticks) |
| `submit_leader(x)` | leader values only | the follower's response at `x` (`ctx.follower_response`), assembled and certified |

Every format ends in the solver's own gate (`trySolution` -> `certifyUserSolution`: bounds,
rows, integrality and complementarity on the full KKT vector, with dual re-derivation), after
the integrality pre-gate. A wrong size, a NaN/inf entry, or a value at or beyond the model's `infinite_bound`
is `kInvalid` and never reaches the MIP; `sink.last_reason()` says why. At the **root** a submission is buffered (`kQueued`): it
joins the round's candidates as `Producer::kUser` and is **certified when the call returns**:
best objective first, stopping at the first acceptance (that point stays armed; the worse
ones are left to `inject_best`, which re-offers the accepted one first, and certifies at most
64 unexamined user points per injection), after **64 certifications** (a hard per-call
limit, both modes), and once the certification's own allowance is spent -- one cap of wall
time measured from the end of `run()` (so a call takes at most ~2x its cap), or the call's
effort account under `BEERS_DETERMINISTIC` -- or the `-t` deadline has passed (the best point
is always tried unless the deadline is gone; points not reached are dropped). The certification time is the heuristic's own (row
time, sepa pool). Verdicts are memoised. Only ACCEPTED user points count in the round's decisions
-- the stop rules (`have_point`, the at-bound short-circuit, the budget latch, the PADM
no-point cap, the pass-found flag that gates DVS no-point) -- and a rejected one stays out of
everything; accepted ones then compete in the one `inject_best` (best objective first). The
table row shows the best accepted objective. User points **never seed a built-in engine** -- the greedy
seed bar (`seed_improves`), the polish bar and the DVS source all skip them, so PADM is seeded
exactly as without registrations. At a **node** each submission is certified at once
(`kAccepted` = certified and better than the incumbent, `kRejected` otherwise); the best
accepted point stays armed for the MIP.

`ctx.follower_response(x)` is the greedy completion's follower LP on a private
`BilevelGreedy` (built on the first request; its HPR fallback seed, which would answer with a
*different* leader, is off). It rounds integer leader columns, clamps `x` to its box, and
reports `kFailed` when the follower LP fails or its response violates the leader's rows. Its
follower LP carries the follower's own rows and the model's bounds, never the presolve-derived
*effective* bounds the built-in completion adopts: those are consequences of the whole KKT
model, leader rows included, valid only where a bilevel-feasible point exists, and at another
leader they can cut off the follower's optimum. A built-in candidate is re-certified anyway; a
response is handed straight to your code, so it must be the optimum itself.

## The context, and the conventions it hides

The context is read-only and valid for one call: never keep a reference to it or to anything
it returns by reference. It carries the instance **as stored** (`ctx.instance()`) -- follower
rows `<=` (the loader negates `>=`), follower objective `dl` in **maximize** convention -- and
helpers that hide both: `follower_objective_min()`, `follower_objective_value_min(xy)`,
`leader_objective_value(xy)` (the value the solver minimises and reports),
`follower_row_activity(xy)` / `follower_rhs()` / `follower_row_sense(r)`. The primal vector
is `[x | y]`, leader first; these are also the first KKT columns. Also: the KKT layout
(`first_dual_col()`, `num_duals()`, the column and row complementarity pairs, original
indices only), the published LP point split into `lp_leader()` / `lp_follower()` /
`lp_duals()` and the alternate SD-free root point, the incumbent, the dual bound, and the
effective column bounds when the MIP published them (`has_valid_bounds()`).

## Reporting

A root call leaves a row named `name()` in the root Heuristics table (star = the injected
point) and a `[heur-attr]` line under `BEERS_HEUR_ATTR`. Under `-V` the solving report's
Heuristics table has one row per heuristic and call point, `name`, `name (sepa)` and
`name (nodes)`, with calls, effort, wall, points and stop reasons (see "Heuristics report"
below). Incumbents a heuristic produces carry `schedule().source_letter`
in the tree table's Src column -- default `E` (external). It must be an ASCII letter or digit
that no built-in source prints; `A B C D F G H I J L N O P R S T U W X Y Z l p u z` are taken
and fall back to `E` with a warning. The `-V` "Src:" key lists built-in sources only. The registered names print as one `User heuristics` row.

## Failure isolation

An exception from `run()` (or `on_solve_start`) is caught **per heuristic**, logged on
stderr (`[user-heur] <name> threw: ...`), and the rest of the portfolio carries on; points it
submitted before throwing are still judged. After **three consecutive** throws the
heuristic is disabled for the rest of the solve.

## Running only user heuristics at the root

`Options::builtin_root_heuristics(false)` (CLI `--no-builtin-root-heur`) switches off every
built-in bilevel **root** heuristic: the root pass engines (completion + polish, DVS root-LP,
PADM root, the alternate-seed pass, the PADM lanes, DVS seeded), the separation-round
completion lane, the end-of-root re-run, DVS no-point, and the MIP-side complementarity RINS
and root λ-overlay (through the HiGHS option `bilevel_root_heuristics`, so no environment
is mutated). None of their engine instances is built. Untouched: upstream HiGHS heuristics,
node PADM (which then builds its persistent instance at its first node run) and node rounding,
and user heuristics. The env knobs (`bilevel_greedy`, `bilevel_clns`, ...) keep working on top (AND).
The banner shows a `Root heuristics  built-in off` row.

## Coexistence

`Highs::setMipHeuristicHook` on the KKT model replaces the bilevel adapter: built-in and user
heuristics then all go silent -- the registry is the supported path. The replacement receives
the kNode call at the node query frequency `setup_root_heuristics` set on the model (see
"Node cadence" above); it implements `runHeuristics` only. The
`kCallbackMipUserSolution` callback is unchanged (bypassed at the hook's call points while the
adapter is installed). User heuristics run in both relaxations, as the built-ins do: under the
internal `mip-lp` (`BEERS_ALLOW_MIP_LP=1`, [solver_options.md](solver_options.md)) the KKT
layout is the same, `follower_response` rounds the integer leader columns, and a point with a
fractional integer column is refused by the integrality pre-gate
([`mip-lp` heuristics](#mip-lp-heuristics-issue-104)).

## `mip-lp` heuristics (issue #104)

Under the internal `-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`) the follower is continuous too, so the
two models differ only in the leader columns `mip-lp` keeps integer. The built-in and user
heuristics run in both relaxations (since issue #104; until then `setup_root_heuristics` switched
completion, rounding, root and node PADM, DVS, the heuristic hook and user heuristics off under
`mip-lp` whenever the leader had integer columns). Each engine keeps the integer columns
integral itself:

- **Completion (greedy).** It fixes a leader point and solves the follower LP. Both of its
  seeds, the supplied LP point and the HPR fallback point, round every integer leader column to
  the nearest integer and clamp to the box (`BilevelGreedy::leader_seed`); the follower response
  at an integral leader is checked against the leader rows.
- **Rounding (the polish).** It fixes the pair sides of a candidate and every integer column at
  its rounded value, then solves the KKT LP under the leader objective; it already did so for
  the binarized linking columns of the exact strong-duality rows.
- **Dual vertex search.** The walk moves on the follower's dual polyhedron, which does not read
  the leader. Each run fixes every integer column of the KKT model at the start point's value
  rounded into its box (`DualVertexSearch::fix_integers`; a seeded start is an incumbent and
  integral already), so every pinned LP optimum is integral there. Until issue #104 the search
  refused every model with an integer column, in both relaxations, so it never ran on a model
  with the exact strong-duality rows. The `-V` line of a call ends in `int_fixed=<n>`.
- **PADM.** The first block keeps the integrality of the certified integer primal columns, the
  integer leader included, so it is a MIP. Such a block solve is bounded deterministically: the
  run's tick clamp is the MIP's LP iteration limit (the clamp over the charge per iteration
  below), which caps every simplex solve of the MIP at the iterations left, and a MIP interrupt
  callback reads its work at the MIP solver's limit checks; the work is booked into the run's
  budget (`mip_solve_work` in
  `padm_block.cpp`: the larger of the MIP's joint-LP work and a charge per LP iteration of
  max(42 000, 1.26 x block nonzeros) ticks). The charge is fitted, not modelled: on ten instances
  of 2 000 to 1 454 686 block nonzeros the wall time per LP iteration of a block solve was
  0.8e-4 to 3.4e-4 s up to about 55 000 nonzeros and grew with the size above (1.3e-3 s at
  189 338, 4.7e-3 s at 1 454 686); max(2e-4 s, 6e-9 s x nonzeros) lies within 0.4x to 2.6x of
  the wall time on all ten, while the joint LP's own work read only 0.03 to 0.34 of it. The
  constants are a fit tied to the LP engine, the MIP solver's internals and the machine that
  measured them; see the calibration caveat in [determinism.md](determinism.md) ("KNOWN
  LIMITATION", under the `BEERS_DETERMINISTIC` default-flip measurement). A block
  solve does only what the callback can
  stop and the charge counts: it runs without sub-MIPs (RINS, RENS, the root reduced-cost
  heuristic) and without feasibility jump, all four switched off in the block
  (`padm_block.cpp`; the feasibility-jump option defaults to on, and on the main model the
  heuristic returns at once because the model has complementarity pairs), whose limit checks do not call back
  (exp-1-500-5-5_0_100: 6.4 of 7.3 s of a one-node block solve in 85 sub-MIP calls), and its
  presolve runs without probing and solution enumeration. Both start with clique extraction
  (`HPresolve::prepareProbing`, `HighsCliqueTable::extractCliques`), which checks neither the
  time limit nor a work limit: on bab6_0_100 (57 120 binary leader columns) one block presolve
  sat 51 s in it, every stack sample inside `extractCliques`, and the solve ended 44 s past
  `-t`. Without it that block solve takes 2.5 s and stops at the clamp, and the run ends at
  `-t`. Separation inside a block is charged through its LP iterations only.
- **User heuristics.** The candidate layout is the same in both relaxations; see
  [Coexistence](#coexistence).

Every candidate ends in the MIP's acceptance (`trySolution`), which checks integrality on the
full KKT vector after the integrality pre-gate of `inject_best`. Under `-V` the solve prints
`[heuristics] enabled under mip-lp: <n> integer leader columns`.

**Measured (issue #104, 2026-12-12/13).** `-r mip-lp -j 1 -t 120`, seed 0, a stratified panel of
63 instances with integer leader columns (interKP 8, xuLarge 5, OR 6, K50xx 4, general 5, weish 2,
rndgraph 4, tree 2, 2AP05 4, bmilplib 3, interdiction 2, miblp 2, MIPLIB-derived 16), the build
before issue #104 (68a27cb95f, heuristics off by the gate) against this branch. The base, PADM
and all-engine arms of an instance ran at the same time on three cores of an otherwise idle
machine, on the final build; the completion and dual vertex search arms (the other engines'
controls off) come from a first campaign whose runs shared the machine with up to two more of
these runs, so their times are coarser.

| arm | solved | time (sgm, shift 1) | root incumbent | mean root primal gap | engine time (s, all runs) |
|---|---|---|---|---|---|
| gate (before) | 32 | 1.000 | 26 | 0.570 | -- |
| completion (first campaign) | 33 | 0.930 | 39 | 0.380 | 6.1 |
| completion + polish (first campaign) | 33 | 0.929 | 39 | 0.380 | 6.3 |
| dual vertex search (first campaign) | 34 | 0.935 | 46 | 0.340 | 28.5 |
| PADM (root and node) | 34 | 0.953 | 47 | 0.208 | 214.8 |
| all | 34 | 0.952 | 53 | 0.177 | 240.1 |

The root primal gap is |root incumbent - best known| / max(|.|), 1 without a root incumbent. The
two instances that only the new arms solve are general20-30-20-20-20-8 (101 s) and
biella1_0_100 (1.1 s); xuLarge1000-1 solved at 118 s in the first campaign and is at the limit
in the paired run, so it is not counted. No run of any arm reports an optimum that differs from
another arm's by more than the gap tolerance, and no Optimal/Infeasible disagreement. On the 29
instances no arm solves, the incumbent at the limit with all engines on is better on 10, worse on
4 (OR5x500-0.25_2.dat-100 by 0.13 %, cap6000-0.900000 by 0.005 %, xuLarge1000-10 -88.84 against
-96, xuLarge1000-3 -94.78 against -99), equal or absent on 15; in the first campaign two other
"worse" cases (eil33-2_0_100, cap6000) were machine load, the paired runs show eil33-2 equal.
On xuLarge1000-10 the root-LP dual vertex search point triggers the first pair restart at node 0
(columns 2454 -> 1654) where the base restarts at node 505 (-> 1475); the restart sequences differ
and the base's -96 is never found. neos-950242_50_50 (`-t 300`; no incumbent in 300 s before):
root PADM finds the optimum 24 in 0.7 s and the run is Optimal in 1.7 s; neos-950242_0_100 stays
without an incumbent.

What PADM costs with MIP blocks. Its budgets were sized for LP blocks: the root run without an
incumbent gets the no-point cap (45 effort seconds at `-t 120`), and node PADM a clamp of 5x its
remaining budget without an incumbent. Under `mip-lp` root PADM without an incumbent spends the
cap on about 30 first-block MIP solves of 1-2 s each, which the work charge counts close to their
wall time (32.6 effort seconds for 37 s on bmilplib_360_4): bmilplib_210_2 2.5 -> 13.6 s,
bmilplib_310_10 3.2 -> 20.7 s, bmilplib_360_4 20.2 -> 65.7 s, where the base's tree finds the
incumbent quickly; on the bmilplib instances 67-92 % of the run is PADM. Over the 65
all-engine runs (the panel and both neos-950242) PADM takes 9.0 % of the run time. Issue #428
removed the margins sized for LP blocks; see [PADM with MIP blocks](#padm-with-mip-blocks-issue-428). Its gains are the root incumbents (47 against
26), the generalized-interdiction family (general20-20-10-20-20-3 32.5 -> 3.8 s,
general20-30-20-20-20-8 solved) and neos-950242_50_50. No run of the PADM or all-engine arms
ends more than 2 s past `-t`; bab2_0_100 ends 98-102 s past it in all three arms, the base
included, outside the heuristics (issue #429). Before the MIP-block repair the rule "skip a
first-block solve whose quadratic size estimate exceeds the clamp" left PADM without its MIP
block on 15 of the 63 instances and on both neos-950242; it skips none now.

The dual vertex search from a fractional start (the root-LP and no-point lanes) fixes the integer
columns at rounded values: in 14 of 21 such runs on the panel that broke a row without a dual
column (`int_row_viol` > 0), and 13 of those 14 found nothing, for 16.8 s of the panel's DVS time;
of the 7 runs whose rounded start broke no row, 6 found a point. A check that skips the walk on
a broken row would save that time and lose one point; it is not built. tree-50_1-5-5_007 (0.6 ->
1.6 s): with PADM's root point (28) the root's stock sub-MIP finds 25 where the base's finds the
optimum 24, which the tree then reaches only at node 297. The polish never improved a root point
under `mip-lp` (about 25 runs): with the integer leader columns fixed at the candidate's values it
re-optimizes only the follower's face and the continuous leader columns, and the completion's
point is already the follower's response there, so it measured neutral at negligible cost and
runs as under `lp-lp`. interKP on a three-seed same-binary panel (8 instances, seeds 0-2, first
campaign): 12 of 24 solved in both arms, time 0.911.

Under `-r lp-lp` a model without integer columns keeps an identical tree: every solved vendored
test instance outside the gated networks keeps status, nodes and objective against the base tip
(1c89d04b86; time-limited runs differ in the nodes reached). The trees of models with binarized
linking columns change: their exact strong-duality rows make PADM's first block a MIP, which
now runs without sub-MIPs, probing and enumeration and under the work charge, and the dual vertex
search now walks on them (2.2 s on the 72 gated networks in total, the seeded walk pivoting until
its dry window, without an improvement). On the 72 gated networks (`tree-*`, `rndgraph-*`,
`-r lp-lp -t 120`) all 72 stay solved with the same optima, and 46 have other node counts; time
0.965 of the base tip in the review's rerun (0.947 in this branch's run).

**Guessed-cutoff sub-MIP** (`bilevel_guessed_cutoff_submip`, `runGuessedCutoffSubMip`,
`beers/mip/RootPrimal.cpp`, issue #275). On these models a good enough cutoff makes the
cutoff-driven reductions collapse the model (interKP-400-100-4-4: about 2 300 nodes under any
cutoff up to 6 500, millions above 7 000, optimum 4 755), and the tree reaches such a cutoff only
when an incumbent below it turns up -- after 5k to 2M nodes depending on the seed. The heuristic
solves the whole model as a sub-MIP under a guessed objective bound, the lower end of the guess
interval plus half the gap to the cutoff:

- **Guess.** The lower end is the dual bound, or the guess of the last call whose sub-MIP ended
  Infeasible when that guess lies between the dual bound and the cutoff. A refuted guess is so
  not tried again while the incumbent and the dual bound stay where they are: the next call
  guesses halfway between it and the cutoff. No call runs while the incumbent is within a
  relative gap of 1e-3 (of max(1, |incumbent|)) of the lower end, so under an optimal incumbent
  the calls stop after a few refutations. A call that ends on its allowance without a point
  refutes nothing. `-V` logs a call when it starts (`[guessed-cutoff] start at work ...`,
  flushed) and when it ends (`[guessed-cutoff] at work ...`); the end line of a refuting call
  ends with `infeasible`.

- **Schedule.** The tree checks it once per plunge, outside the stock heuristic budget. It runs
  once the solve's LP iterations outside heuristics reach 50 000, then when they reach four times
  the work at its previous call. Each call may spend a tenth of the work so far, divided by four
  for each call in a row before it that found no better point, so under a standing incumbent
  every call after a miss gets the allowance of the call before it while the work quadruples. A
  call that finds a point resets the share, and so does a tree incumbent that has closed a
  quarter (the incumbent trigger's share) of the gap between the incumbent after the last call and
  its dual bound at that call; this reset test runs before the setup test below. For all calls
  together, hits or not, the schedule guarantees at most 2/15 of the work: each call spends at
  most a tenth of the work at its milestone, and the milestones are at least four times apart.
- **Misses.** They are where the cost goes: on the assignment-interdiction instances the
  incumbent is optimal from the first call and each call searches its whole allowance below it,
  while the weish11.dat-50 and mod010 hits also take a full allowance, so nothing early in a call
  tells the two apart. The tree does: the hits measured after a miss came after it had closed
  0.42 to 0.75 of that gap (mod010, K5050W15.KNP, plusBCPIns_15_9_4), while the improvements
  between misses on the assignment instances close 0.03 to 0.36 of it, mostly under 0.3. One hit
  is given up (general20-20-20-20-20-8 at seed 1, after a 0.0008 improvement, in a fourth call of
  322 734 iterations).
- **Allowance.** An estimate of the sub-MIP's presolve and root (0.07 iterations per nonzero) is
  charged first, and the call is skipped when it alone exhausts the allowance; a skipped call is
  not a miss. The rest is the sub-MIP's LP iteration limit: checked at its limit checks, and
  capping each of its simplex solves and nested sub-MIPs at what is left; measured over 37 calls,
  a call ends at most 19 iterations (0.4 %) past it. The sub-MIP does not restart. A solve that
  ends below 50 000 iterations never runs it.
- **Accounting.** The sub-MIP's LP iterations go to their own counter, reported in the solving
  report as `+ N (guessed-cutoff sub-MIPs)` beside the LP iterations, and are not part of the solve's LP or
  heuristic iteration counts. A call that finds nothing therefore leaves the stock heuristics'
  budget (`moreHeuristicsAllowed`) and the tree as they are.
- **Soundness.** Nothing the sub-MIP learns under the guess leaves it: no bounds, cuts or
  conflicts. Its infeasibility only moves the next guess, which steers the heuristic and bounds
  nothing. It is not taken as a dual bound: on a pair model an Infeasible status is not always a
  complete search (a sub-MIP whose stored point fails the original-space check can end
  Infeasible), and a guess stays more than the optimality tolerance below the incumbent, so a
  bound at it would not close a tree on its own. Only a feasible point leaves the sub-MIP,
  through `trySolution` and the bilevel feasibility check every sub-MIP point passes, and it does
  not enter the fixing-rate statistics of the other sub-MIP heuristics.
- **Restart.** A point that closes a quarter of the gap at its call (the incumbent trigger's
  share) asks for one restart (`consumeGuessedCutoffRestart`), checked where the incumbent trigger
  is and on its terms otherwise (restarts allowed, presolve on, under 0.1 of the tree weight
  pruned, and after an unchanged rebuild a cutoff that decides something;
  a check whose probe pass proves the point optimal closes the tree instead:
  [restart_policy.md](restart_policy.md), issue #271). It is served once the synced incumbent
  has reached the point's objective, and any restart drops it. The incumbent trigger alone misses such a point when its tree started without
  an incumbent or its two restarts went to earlier points above the threshold
  ([restart_policy.md](restart_policy.md)).
- **Scope.** Pair models with integer columns, main MIP: `-r lp-lp` never runs it, and the
  literature preset sets the option off.
- **Threads.** At `-j >= 2` only worker 0 calls it, inline in its plunge. Worker 0 runs the
  pauses, so the other workers keep plunging while a call runs. A call on another worker would
  park them all at the next pause until it returned. When any heuristic worker may call it,
  three of nine calls at `-j 8` on K5050W05.KNP and gmu-35-50_0_100 run on worker 1 and park
  six workers for 0.8 s, 12.9 s and 8.7 s. On a `-j 8` panel (6 instances, seeds 0-7) the
  workers' idle time (the `[worker-profile]` gap to the busiest worker, summed) falls from
  77.6 to 6.7 s per run on K5050W05.KNP and from 147.0 to 4.5 s on gmu-35-50_0_100 with the
  calls on worker 0, at a time ratio of 1.010 over 48 paired runs. Up to `-j 4` worker 0 is the only
  heuristic worker once there is an incumbent. The tree's stop flag is set when the other workers end
  the tree (an infeasible global domain, or a node, leaf, time, memory or objective-target
  limit, the free-memory floor included, which the workers test at each pass of their loop):
  no call starts once it is set, and a running call ends at the sub-MIP's next limit
  check, or inside its presolve or complementarity root probe, which poll the flag too (#325),
  and offers the point it has like any other. Its point waits in worker 0's bound until
  the pause right after the plunge syncs it, and the asynchronous tree's restart is served
  there. A `-j 4` seed panel (9 instances, seeds 0-7, develop at 2f7c12a2b5,
  `guessed-cutoff-threads-20261207.md`) has the option on against off at 0.76 of the time in
  shifted geometric mean (70 against 69 of 72 solved): interKP-400-100-4-4 0.22,
  K5050W12.KNP 0.56, mod010-0.100000 0.81, K5050W15.KNP 0.80; the assignment-interdiction
  controls pay up to 1.21 (2AP05-18). The calls cost more wall time at four threads, since a
  call runs on one thread while its allowance is a share of the work of all four (up to 134 s
  of calls in a 300 s run of interKP-400-100-4-3).
- **Refuted guesses measured** (issue #287, develop fe5cb86b61 against the refuted-guess lower
  end, report `refuted-guess-20261207.md`). On interKP-400-100-4-4 a first incumbent below
  about 6 050 puts the first guess below the optimum 4 755, and its sub-MIP ends Infeasible in
  presolve (0 LP iterations). Repeating that guess, the run ends on the time limit: 6 of 64
  one-thread seeds (seeds 10-73) and 1 of 72 four-thread seeds. With the guess formed above the
  refuted one, the second call (at 200 000 iterations) finds 4 755 on every such run, and the
  check closes the tree: the six one-thread seeds end Optimal in 19 to 57 s, eight four-thread
  seeds in 8 to 12 s (72 of 72 solved against 71). A one-thread panel of 15 instances, seeds
  0-9, keeps every tree: 6 calls end Infeasible (mod010-0.100000, weish11.dat-50), each the
  last call of its run.

**Candidate one-opt** (`bilevel_candidate_one_opt`, `setupCandidateOneOpt`, `candidateOneOpt`,
`beers/mip/RootPrimal.cpp`, issue #281). On the generalized-interdiction family each leader
row has its own binary that relaxes it (coefficient -1e5 in the row, objective cost 1e5), so the
objective counts relaxed leader rows in units of 1e5 plus a fine part far below one unit. The
incumbents keep the same set of relaxed rows; a point that relaxes one row of that set fewer is
found only deep in the tree, and the leaves on the way often hold a relaxing binary at 1 that
their row does not need, because a branching fixed it there. Such a leaf arrives a whole unit too
high, or is discarded when it does not beat the incumbent.

- **The step.** Before any candidate point is offered (both incumbent funnels, every source),
  each integer column with an objective cost that no complementarity pair holds and that is in
  no row of a row pair moves towards its cheaper bound as far as its rows (within the
  feasibility tolerance) and its bounds allow. The column list comes from the presolved model at
  every setup; a sub-MIP has an empty list, its points are moved where the main solve receives
  them.
- **Soundness.** The moved point keeps the follower's problem and every pair as they are, so
  it stays feasible for the single-level model when its rows hold; it is offered through the
  ordinary acceptance (`addIncumbent`), which re-checks it in the original space. When the
  acceptance rejects it, the point as given is offered after it (`-V` logs `[one-opt] ...
  rejected by the acceptance`). At `-j >= 2` a worker buffers the moved point and the point as
  given behind it, and the acceptance at the next sync takes the second when it rejects the
  first. Nothing else leaves the step. `-V` logs a moved point that is taken as
  `[one-opt] objective a -> b at node n`.
- **Scope.** An offline scan of the 434 instance files finds such columns on 78 instances: the
  45 generalized-interdiction instances and 33 MIPLIB-derived ones. The list is built on the
  presolved model, which can hold such columns where the files do not (weish11.dat-100). Every
  `-r lp-lp` model, and every run with the option off or under the literature preset, gets an
  empty list and keeps its tree.
- **Measured** (`-r mip-lp -j 1 -t 300`, seeds 0-9, against develop d90cd54252, nine
  generalized-interdiction instances that carry the seed swing): 81 of 90 solved against 76,
  shifted geometric mean 0.955 of develop (0.890 without general20-30-10-20-20-7);
  general30-30-20-20-20-8 0.72 with 10 instead of 6 solved, general20-20-20-20-20-8 0.84. One
  known cost, general20-30-10-20-20-7 1.67: at node 0 the step moves a fine leader binary, which
  frees a relaxing binary, so every seed holds a 3-unit incumbent from node 0 and the
  incumbent trigger (`restart_policy.md`) has no improvement to fire on. The tree size there is
  set by when the first point below 300 000 arrives: from a dive within the first 33 000 nodes
  (0.58M-0.92M nodes in all; with the option off, the dive after the triggered restart on 5 of 10
  seeds) or only once the dual bound reaches the 3-unit band (1.09M-1.82M). With the step no seed
  draws the early dive. A restart for the root point does not bring it back
  ([measured_negatives.md](measured_negatives.md), issue #285). 20 controls from other families at three
  seeds: it moves points on weish11.dat-100 (2 of 3 seeds, 0.79); the other runs keep the trees
  of the option off. On the 33
  MIPLIB-derived instances, seeds 0-2, `-t 120`, it moves points only on cvs16r128-89 (same
  primal bound at the time limit); every run that ends solved keeps the tree of the option off.


## PADM with MIP blocks (issue #428)

A PADM run's budgets were sized for LP blocks, whose solves are cheap and stop long before a
budget. A MIP 1st block (integer leader columns under `-r mip-lp`, or the exact strong-duality
rows in either relaxation) reaches whatever it is given, so three margins that LP blocks never
touched became spend. The 2026-12-12 `-r mip-lp` campaign (434 instances, 300 s, seed 0) had
root PADM at 2477 s in total against 167 s before #420, 112 instances above 5 s, bmilplib 4.24x
and xuLarge 1.24x; root PADM runs that found no point took 1480 s of it. The ten instances #420
newly solves need little PADM (root at most 1.6 s, node at most 4.2 s each; their points come
after the first block solve). Three rules remove the margins; none adds a constant or an
option.

- **The work clamp binds inside the block.** It used to be read only in the MIP interrupt
  callback, at the MIP solver's limit checks, so a block's root LP ran through it
  (neos-934278_50_50: a node block's root LP of 407 393 iterations, 193 s, 4.1x its clamp;
  netdiversion_0_100: one root block solve of 222 s, charged 583 effort seconds against a clamp
  of 4.1). The clamp is now also the block MIP's LP iteration limit, the clamp over the charge
  per LP iteration (`mip_iteration_limit` in `padm_block.cpp`), so the iterations the charge
  counts are the ones the limit stops. The MIP caps each simplex solve at the iterations left,
  as a budgeted sub-MIP does (`Highs::setMipLpIterationLimit`), and at the limit it stops instead
  of running the interior-point recovery of an unbudgeted MIP (that recovery turned a 2.2 s
  clamped root LP of lectsched-5-obj_50_50 into 28 s).
  The limit is exact at the block's root, where the runaway solves were. After node 0 the
  count of iterations left reads a counter that tree, separation and dive iterations reach
  only later, so a block solve with nodes can pass the limit (22 of 1281 clamped block solves
  on the panel below, by 1.05x to 3.62x); there the interrupt callback is the stop, as before.
- **No node safety margin.** Node PADM without an incumbent clamps a block solve at 5x the
  remaining budget, which normal LP block solves never reach. A MIP block reached it in every
  such run, so each run spent five node budgets (neos-950242_0_100, air04-0.1, bab5, co-100,
  loue, rahue, toguru: about 75 effort seconds per run without a point). A MIP 1st block gets
  factor 1 with or without an incumbent.
- **The no-point allowance buys the first point.** A root run that starts without any point
  gets `padm_nopoint_cap` (45 effort seconds) instead of the pool left. With MIP blocks it spent
  the allowance on improvement rounds after its first point: on the panel below the 40 root
  runs that found a point spent 114 effort seconds before it and 385 after it, and the rounds
  improved the point in 5 of them (three within 0.65 effort seconds; neos-1109824 after 6.2 and
  pg5_34 after 35.6). Once such a run holds a point of its own, its budget falls to what a run
  with a point in hand gets, the pool left, floored at 1 s (`Options::point_tick_limit`). The
  rule acts in deterministic mode only, the default.

LP blocks keep every rule they had; `-r lp-lp` trees are identical on 26 of 26 instances
(OR, air04, atlanta-ip, bab2, core2536, eil33, enigma, ex10, general, highschool, interKP, lseu,
momentum1, mushroom, n3seq24, neos-950242, nursesched, rndgraph, s250r10, satellites2, sing326,
sorrell3, square41, tree, vpphard, xuLarge; the rndgraph and tree instances have exact rows and
MIP blocks).

**Measured** (`-r mip-lp -t 300 -j 1`, seed 0, 64 instances: the bmilplib and xuLarge instances
slowed by #420, the ten #420 gains, 25 instances above 5 s of root PADM across families, and
8 controls). Charged PADM work (deterministic, effort seconds summed over the panel):

| arm | root PADM | node PADM | gains solved, same tree |
|---|---|---|---|
| before (#420 + #432) | 1756 | 1361 | 10 |
| clamp inside the block + node factor 1 | 1179 | 524 | 10 |
| + allowance ends at the first point (shipped) | 926 | 531 | 10 |

Wall time on an otherwise idle machine (the three arms of an instance at the same time, one core
each): 41 of 64 solved in both arms, shifted geometric mean 0.956 on the 41 (bmilplib 0.957,
xuLarge 0.914), root PADM 1166 -> 689 s summed over the panel. The ten #420 gains keep their
trees (seed 0, and seeds 1 and 2 on the nine generalized-interdiction instances). Two primal
bounds at the time limit move: pg5_34_0_100 -11759 -> -11527 (its improvement came 35.6 effort
seconds after the first point) and nursesched-sprint02_0_100 1114 -> 1121 (its node point comes
from a block solve that the root's clamped solves start differently); netdiversion_0_100,
neos-934278_50_50 and the other runs without a point stay without one, at a fraction of the
PADM work.

What remains is PADM inside its ordinary budgets: the 15 s root pool and the node pool of 5 %
of the time limit, which MIP blocks spend where LP blocks did not (bmilplib_310_10: 12.6
effort seconds of root PADM inside the pool, against 0.1 s under `-r lp-lp`). The charge per
LP iteration is a fit within about 0.4x to 2.6x of the wall time; it does not see the root
restarts inside a block MIP (xuLarge500-4: eleven per block solve, presolve 0.84 s of 2.27 s)
or the separators' own work (cvs16r128-89_50_50: 40-50 % of a block's wall time in the mod-k
separator's GF(k) solve, which counts no ticks). Candidates that also cut the ordinary
budgets were measured and not shipped ([measured_negatives.md](measured_negatives.md),
"PADM budgets for MIP blocks").

### Partial minimum without the confirming alternation (issue #448)

PADM declares a partial minimum, and updates the penalty (or, on a bilevel feasible point,
starts an improvement round or ends), when two alternations at one penalty end at the same
point (`eval_partial_minimum`, distance at most `partial_minimum_tol_` in both blocks). That
needs a confirming alternation. The 1st block's costs are the leader's objective minus the
penalty times the 2nd block's duals, and nothing else edits a block or the penalty inside a run
except where the loop acts on an iterate. Once the costs the 1st block would get from the 2nd
block's point now are exactly the costs it was just solved with, its next model is its last
one, and the confirming alternation would solve both blocks on the models they were just
solved on and return what is known. On a census of 14 `-r mip-lp` instances 4 to 14 of the 11 to 30 MIP block solves of a
root run were such confirmations.

After a pass in which both blocks were solved (certified) and the loop did not act, the loop
now checks that equality (`PadmReformulation::first_costs_repeat`, the next costs built as
`update_1st` builds them and compared exactly: within a tolerance the next model differs by
the penalty times the dual change, up to a penalty of 1e6, and the loop solves it as before).
Costs rather than the 2nd block's point: a change in duals that do not enter the 1st block's
costs leaves its model as it is (mitre-0.500000 under `-r mip-lp`: 4 such confirmations in its
root run; a test on the 2nd block's point missed them, and the re-solves did not only cost work:
the run took another path, 5 alternations and 1 penalty update instead of 8 and 3, so a re-solve
of the same MIP from another start returned another point). With a MIP 1st block a real
confirming solve starts from another MIP start and could return another of several optima; the
rule takes the last one, as the memory of #460 did. If it holds, the loop runs the checks it runs before an alternation
(`terminator_`: maximum iterations, stop, tick and wall limits), counts the confirming
alternation as made (iteration and inner iteration, one more unimproved objective, the partial
minimum) without solving it, and acts on the partial minimum at once
(`confirmations_skipped`). The rule is symmetric in effect: when the 1st block's point does
not change, the 2nd block is solved on its last model (a cheap warm re-solve), returns its last
point, and the same check fires in that pass. So one side unchanged means the partial minimum
is declared in that pass. One code path for LP and MIP blocks, root and node PADM, the lanes,
both relaxations and both modes. An improvement round edits the cut and resets the penalty to
its initial value; it is the loop acting, after which the next pass builds a new 1st model.
A counted confirmation solves nothing and charges no work, so the run reaches its budgets (the
no-point allowance, the pool, the clamp per block solve, the node pool) later.
`BEERS_PADM_DEBUG` prints the count at the end of the `[padm-root-dbg]` and `[padm-node-dbg]`
lines.

It replaces the MIP block memory of #460 (a MIP block returned its last solution when its
model was unchanged). Inside a run the memory fired exactly when the 1st block's costs repeated,
which is what the rule tests one step earlier, so the rule saves the same solves and the memory
is gone.

**Measured.** The effect against the base before #460 is that of #460 (`-r mip-lp -t 300 -j 1`,
seed 0, the 89-instance panel of #428 and #447, base fd1a5f1736): 59 of 89 solved in both arms,
no flip, 57 of 59 on their trees (bmilplib_460_1 reaches a point inside its tick budget,
general30-20-20-20-20-3's node PADM runs see another remaining budget); root PADM charged 1126
-> 965 effort seconds, node PADM 718 -> 677; wall time from paired runs on an otherwise idle
machine 0.941 (shift 10), bmilplib 0.770, xuLarge 0.954.

Against ports 4f14495eab, which had the memory of #460 (seed 0): `-r mip-lp -t 300 -j 1`, the
same panel run deterministically on one machine: 59 of 89 solved in both arms, all 59 on the
same tree, the same root and node PADM charge (965 and 677 effort seconds), the same primal
bound on all 30 unsolved runs. Paired wall times on an otherwise idle machine, on the 60
instances solved there in both arms (neos-686190_0_100 finishes inside 300 s on the idle
machine, not on the loaded one, hence 60 against 59): 1.000 (shift 10), bmilplib 1.001,
xuLarge 1.002, 60 of 60 on the same tree. `-r lp-lp -t 120`, 24 instances without exact rows
and the 72 exact-row networks: all 96 solved and identical (status, nodes, LP iterations,
objective); the rule fired in 83 of them (877 confirmations), LP blocks included, without
moving a tree. Literature preset, `-r lp-lp -t 120`, 31 instances (satellites1-25 and
synth_sd_rowwise_lb02104 among them): the 19 solved runs keep their trees; the other 12 end on
the time limit, where the node count reached moves with the wall time (one of the 12 is
identical); the rule fired in 19 runs, 7 of them among the 12.

## Zero registrations change nothing

Every new path is guarded on a registration (or on the option being off). Checked when this
landed: `beers` output with default options -- objective, nodes, the heuristics table,
the whole log up to timing figures -- is identical to the pre-feature build on all 36 vendored
instances, with and without `-V`; ctest `beers_user_heur_portfolio_*` re-checks that two no-op
registrations leave the built-in log unchanged.

# Heuristics report (issue #461, 2026-12-15)

The solving report carries what a heuristic budget per solve has to be judged
against. At default verbosity it adds one row, `Work`: the solve's own work W
at the end of the solve and of the first root evaluation, in effort seconds
([determinism.md](determinism.md), "The solve's own work"). Under `-V` the
parts of W follow, and at the end of the report one Heuristics table replaces
the old fire-count summary (bmilplib_460_1, `-r mip-lp -t 300 -j 1 -V`):

```
  Work               30.915 effort-s (root 1.799)
                     15.190 joint LP, 0.000 face, 11.689 clean-up, 0.000 completion
                     3.909 probe, 0.128 SD root, 0.000 root race
                     tree workers: 26.879 master, 0.000 others, 0.000 retired
...
  Heuristics         7 runs, 57.053 effort-s booked, 25.859 s wall (stock HiGHS heuristics not counted)
                     W 30.915 effort-s at the end, 1.799 at the end of the root
                         calls  pt0 found  acc  effort-s   wall-s  own/pool/cap/clamp/probe/deadline/skipped  charges
    DVS (root LP)            1    0     1    0     0.067    0.055  1/0/0/0/0/0/0  none
    PADM                     1    0     1    1    36.213   19.868  0/1/0/0/0/0/0  root pool
    PADM (nodes)             1    0     0    0    16.044    5.810  0/0/0/1/0/0/94  node pool
    Randomized rounding      5    -     -    -         -    0.000  5/0/0/0/0/0/0  none (calls are invocations; books no effort), 0 LP it.
    CLNS                     4    2     0    0     4.729    0.125  2/0/2/0/0/0/0  own
    Root reduced cost        4    -     -    -         -    0.000  4/0/0/0/0/0/0  none (calls are invocations; books no effort), 0 LP it.
    RENS                     4    -     -    -         -    0.000  4/0/0/0/0/0/0  none (calls are invocations; books no effort), 0 LP it.
    RINS                   574    -     -    -         -    0.000  574/0/0/0/0/0/0  none (calls are invocations; books no effort), 0 LP it.
    Guessed cutoff           0    0     0    0         -    0.000  0/0/0/0/0/0/1  own (books no effort)
                     final incumbent (by letter and objective) D: no heuristic row matches
                     incumbents by source A 1 D 6
                     pools charged: root 36.21330144 (rows 36.21330144), node 16.04404046 (rows 16.04404046)
```

One row per engine, cumulative over the solve, in the order the rows first ran:
the bilevel engines (`HeuristicResults::tally_run`, booked where each engine
records its root-table row) and then the engines the MIP solver runs itself
(`MipCounters::bookHeuristicRun`). The columns:

- `calls`: runs. A call its budget refused is not a run; it counts under `skipped`.
- `pt0`: runs that started with a point in hand, by the root pass's definition
  (`have_point`: the best point within `kHeuristicPointGap` = 0.5 (`MipHeuristicHook.h`) of the root dual
  bound, relative to max(1, |best|)); outside a root pass the same test on the
  tree's incumbent.
- `found`: runs that produced a point; `acc`: runs whose point the acceptance
  gate took when it was offered (the injected root candidate, a node PADM point,
  a CLNS or overlay incumbent). `acc` counts runs, while "incumbents by source"
  below counts improvements of the incumbent: a CLNS run publishes through
  `addIncumbent` and can improve it several times, so `N 2` there next to
  `acc 1` on the CLNS row is consistent.
- `effort-s` (under `BEERS_DETERMINISTIC`, the default) or `budget-s` (in wall
  mode): what the engine charges its account, in the account's unit -- effort
  seconds (`BEERS_TICKS_PER_SEC` work units each: the completion's and the
  polish's LP work on the auxiliary-LP clock, PADM's block measure, DVS's and
  CLNS's work models, the user heuristics' accounts) in deterministic mode,
  the wall seconds its budget is charged in wall mode. An engine that charges
  no account books what it would charge. `-` where the engine books nothing.
- `wall-s`: wall seconds.
- the stop reasons: `own` (the engine's own end: converged, dry, found, the
  penalty stall, an exception), `pool` (the shared allowance its cap came from:
  the root pool or the no-point allowance for serial PADM, the pass-entry pool
  for a lane, the node pool for node PADM), `cap` (its own per-call cap: the
  polish's 5.43, DVS's per-call cap, CLNS's ladder budget or node limit, a user
  heuristic's `time_cap`, the guessed-cutoff sub-MIP's iteration allowance),
  `clamp` (a PADM block solve or the overlay's clean-up LP cut at its tick
  clamp), `probe` (PADM's progress probe), `deadline` (the `-t` wall, or for the
  uncapped completion a work stop at the effort the whole limit had left),
  `skipped` (the engine was due and a budget refused it: the root chain's stop,
  a DVS cap below its 0.05 floor, the lifted PADM run without no-point
  allowance, the separation-round completion after the pool, node PADM after
  its pools, the guessed cutoff whose setup exceeds its allowance).
- `charges`: the account the engine draws, passed by the engine itself with
  each run (`tally_run`, `bookHeuristicRun`): `root pool`, `node pool`, `own`
  (CLNS's ladder budget, a user heuristic's account, the guessed cutoff's LP
  iterations) or `none`.
- `-` in `pt0`, `found` and `acc`: not measured (the stock HiGHS heuristics).

Below the rows: the final incumbent's tree-table letter and the row credited
with it, "by letter and objective". The rule is an approximation: the first
row of that letter whose best accepted objective equals the final objective
(relative 1e-6), and nobody when no row matches. It cannot tell two engines of
one letter apart that accepted the same objective, and a point whose
objective moves between the engine and the final report (an offset after a
restart) is credited to nobody. Then the improving incumbents by letter, and
the check that the rows charging the root pool and the node pool add up to
what those pools were charged, in the pools' units in both modes. The head
row's run total leaves out the stock HiGHS heuristics.

What the engines do not book today, reported as such and not modelled here:

- The stock HiGHS heuristics (randomized rounding, shifting, ZI round, root
  reduced cost, RENS, RINS, feasibility pump, central rounding) book no
  effort: their rows carry calls, wall and the LP iterations they add to the
  worker's heuristic count. Their `calls` are invocations, including the ones
  HiGHS's own effort gate inside the heuristic ends at once (in the tree
  RINS is invoked at every node with an incumbent: 958 291 invocations and
  21 s on the 89-instance mip-lp panel). Their points appear only by letter
  (`R`, `I`, `Z`, `F`, `C`; `L` for every sub-MIP, the guessed-cutoff one
  included; `H` for the heuristic dives), so their `pt0`, `found` and `acc`
  print `-`.
- The guessed-cutoff sub-MIP is accounted in LP iterations (its own ledger).
- The root lambda overlay charges no account: its row shows the LP work of its
  clean-up and repair LPs, marked "not booked".
- PADM lanes charge no pool; their rows show their effort, and a lane's stall
  rescue is inside its lane row (the serial runs' rescue has its own row).

# Staged: root/node heuristics (from source comments)

## PADM twin lanes (2026-09-29)

At `-j >= 2` the root portfolio pass runs cold PADM **lanes** beside the
serial chain (`bilevel_padm_lanes`, default 1).  The chain -- completion, polish,
padm-root, the alternate-seed pass, DVS -- is lane 0.

Mechanism:

* Launched at pass entry, after the at-bound skip and before the completion,
  each on its own `std::async` thread: `padm-dual-first` ("PADM (dual
  seed)") at `-j >= 2`, `padm-scale-aware` ("PADM (penalty)") as well at
  `-j >= 3`.  Both start from the published root LP point (never the SD-free
  alternate point), without the greedy warm start or its objective cut.
  `padm-dual-first` seeds the root DUALS (`warmstart_2nd`, so the
  alternation opens on the primal block) at the low opening penalty, with
  the low-open stall rescue -- which can spend a second lane budget while
  the MIP thread waits at the join; `padm-scale-aware` seeds the root primal
  at the scale-aware penalty.
* Each lane builds its own PADM instance on its own thread with
  `threads = 1` (a fresh thread has its own HiGHS scheduler), from build
  inputs snapshotted off the KKT model on the MIP thread (one copy of those
  and of the root point per pass, shared read-only), and destroys it when
  the run returns.  Nothing is cached across passes: PadmReformulation
  cannot remove an objective cut, and a reused instance would carry warm
  bases, so a lane stays cold on the second (`root_done_portfolio`) pass
  only by rebuilding.  `padm_run_lane` touches no manager state -- no
  `PadmState::problem`, no pool draw, no table row, no injection; the MIP thread
  records the rows at the join.  By default a lane writes nothing to
  `std::cout` (block output off; PADM's progress lines go to stderr only
  under `BEERS_PADM_DEBUG`); every exception (bad_alloc on a giant
  included) becomes an empty candidate.
* Budget: the pass-entry soft pool (`heur_pool_`), through `heur_budget`
  and the -t wall clamp like every engine; no no-point override, and never
  charged to `heur_spent_`, whose `heur_pool_left() <= 0` gates the sepa
  lane's completion.  **A lane's result is a function of its tick budget
  only; the wall cap is a safety net at 2x the budget and a lane it cuts
  contributes nothing.**  MIP 1st blocks (certified integer leader
  columns) count no ticks;
  such a lane is bounded by the wall safety net only; if it completes on
  its own its point is kept (deterministic), if the net cuts it the point
  is dropped (rndgraph-80_1-3-3_007, a binary SD-exact leader: the lane
  completes in 0.17 s and takes node 0 from 7.125 to 6.514).  The stall
  rescue gets what the first attempt left of the ONE tick budget, gated
  on at least one effort-second of it (never on wall).  Every LP block
  solve of a lane is tick-clamped to the run's remaining budget (`Options::clamp_every_solve`; the serial
  padm-root and padm-alt do the same in deterministic mode since 2026-11-15,
  after a stalled 1st-block re-solve ran 298 s on a 15 s pool, see
  determinism.md, "Root-PADM work budget"; node PADM in
  deterministic mode clamps at 1x with an incumbent and only at the safety
  factor `kNodePadmSafetyClampFactor` = 5x without one, see
  `Options::clamp_factor` and determinism.md, "Node-PADM work budget"),
  so the tick budget ends the run.  In wall mode (`BEERS_DETERMINISTIC=0`)
  the wall cap, `kLaneWallFactor` = 2 x the budget from lane
  start (build and stall rescue included; the rescue gets what is left of
  it), within the -t wall, fires only when the tick calibration mis-rates
  the lane's work by more than 2x.  In deterministic mode (the default) a
  lane has no wall cap of its own: only the `-t` deadline can cut it
  (`padm_run_lane`; checked 2026-12-15).  PADM records which limit ended the run
  (`PadmHeuristic::stop_limit`: ticks / wall / stop flag / other -- other =
  a sub-solve's iteration limit, cutoff, out of memory or unflagged
  interrupt with ticks left, whose point -- one from a completed,
  feasibility-checked iteration -- is kept; out of memory is the one
  non-deterministic member of that list); a wall-cut lane -- by the safety
  net or by the -t deadline -- keeps its table row without objective and
  its candidate is dropped, exactly like the at-bound stop below.
  Measured (espresso `padmlanes-j4-esp-300`, before any wall cap):
  OR30x250-0.25_9.dat-0 lanes of 299.9 s and 56.6 s against a 15 s pool --
  its 1st block is an LP, and ONE of its solves ran 1.3e9 ticks in 30 s at
  `-t 120`, ~5x slower than the calibration; s250r10_0_100 62.5 s,
  s100_0_100 53.2 s, supportcase6_0_100 17.1 s.  With the safety net:
  OR30x250 at `-t 120` both lanes wall-cut at 12.0 s (pool 6 s) and
  dropped, identically idle and under four CPU hogs; s100 at `-t 300` the
  dual-seed lane wall-cut at 29.9 s (its cold 1st-block solve spends the
  wall outside simplex ticks: 1.06 effort-s), the penalty lane ended by the
  progress probe at 12.8 s.  The MIP thread waits at the join, so a lane
  that runs to its cap adds up to 2 pools to the root: OR30x250 at `-t 120`
  root 0.79 s without lanes, 12.85 s with.
* At-bound stop: no lanes when the pre-pass check already has an incumbent at
  the root bound; once the chain attains the bound, a stop flag on each lane
  instance (`PadmReformulation::set_stop_flag`) interrupts the running block
  LP at its next simplex iteration and ends the alternation (a MIP 1st block,
  under imposed integrality, is only stopped when its solve returns).  A
  stopped lane's row is still recorded, but its candidate is DROPPED: the
  point it holds depends on when the flag landed, and at the bound it would
  sort first and could take the injection, so the incumbent would change
  from run to run -- while the chain already holds a point within the gap.
* Join: after the chain's own seeded DVS, the lane candidates are appended
  after the chain's in the fixed order dual-first, scale-aware, whatever the
  finish order -- the table rows and `BEERS_HEUR_ATTR` list them that way.
  inject_best keeps the best objective; its sort is stable, so a tie goes to
  the chain, then to the first lane.
* DVS from both sources: the seeded walk runs FIRST from the chain's own
  best candidate, before the lane candidates are appended -- exactly the
  call a lanes-off pass makes -- and THEN, only when the best lane point is
  strictly better than that source, once more from the lane point (row
  `dvs-lane`, "DVS (lane)", same cap and parameters, src=<lane tag> on the
  -V line).  Both compete in inject_best.  A better objective is not a
  better DVS seed: on 2AP05-2 the dual-seed lane's -29.5 walks to nothing
  while padm-root's -25.75 walks to the optimum -47.375 (the `-j 1` path);
  on 2AP05-15 the lane's -46.4 walks to -49.6 where the chain's source
  reaches -46.27.
* Memory gate (5e6 KKT nnz, a constant): each lane instance is a
  full InstanceData copy plus two HiGHS models.
* The test hook `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` is the measurement arm:
  the same two runs with the same budgets, one after the other after the
  alternate pass, at any `-j`.

What the code GUARANTEES: the lanes never write chain state, and the serial
chain's engines, their order and their budget rules are unchanged.  What it
does NOT guarantee is the chain's OUTCOME.  The lanes can move it through:

* padm-root's (and padm-alt's) cap, through the completion's WALL draw on
  the pool: lane contention for memory bandwidth can slow the completion,
  and padm-root is capped by `heur_pool_left()`.  Same mechanism as machine
  load at `-j 1`; accepted, and the nnz gate keeps lanes off the giants
  where the completion is heavy.  (A tick-denominated completion draw was
  considered and rejected: it would put effort seconds into the wall-charged
  `heur_spent_` that `budget_check` and the sepa gate also read.)
* `chain_stop`, the between-engine stop, through the same wall draws.
* DVS (lane) and CLNS after the pass, which start from the best lane point
  or the best incumbent (DVS (seeded) always starts from the chain's own
  source).

Measured before the lanes (the twin experiment, `-t 60 -j 1`, the 81
instances whose node-0 incumbent misses the optimum): the greedy seed is
neutral for PADM's basin -- a cold twin from the same seed side ties the
seeded padm-root on 21 of 23 and never wins; the duals-first and the
scale-aware twins add 4 root optima (2AP05-15, xuLarge1000-3, xuLarge500-1,
xuLarge600-7) and lose none; no twin produced a point where the seeded run
found none.

OBSERVED with the lanes (18-instance check set, `-t 60`): the chain's own
rows were identical with and without lanes on all 18; the node-0 incumbent
was never worse, better on 3 at `-j 2` (one lane) and 6 at `-j 4`; at
`-j 4` 2AP05-15, xuLarge500-1 and xuLarge600-7 reach their optimum at node 0,
xuLarge1000-3 gets the scale-aware lane's -144.695 (as at `-j 1`) but CLNS
finishes at -144.737 there instead of the optimum -144.847 it reaches from
the same seed at `-j 1`.  Lane runs cost 0.002-4.2 s each.  Re-running three
of them at `-j 4` under four CPU hogs gave identical lane objectives and root
incumbents.  `ex9_0_100 -j 4 -t 120` (the completion attains the root
bound): root block 10.04 s without lanes, 10.09 s with; both lanes stopped
at 1.5 / 1.3 s, next to the completion's 1.5 s.

## FJ and the PADM portfolio removed 2026-09-29

Deleted: the pair-aware Feasibility Jump engine (`bilevel_fj.*`: root run,
`-j >= 2` bus lane, node bursts, the FJ/PADM ladder and the per-pair PADM
penalty weights fed by its bump profile), the parallel PADM portfolio
(`padm_portfolio.hpp` and its switch), the cross-heuristic bus built
for the two, and the greedy side lanes of the `-j >= 2` lane plan.  All of it
was default-OFF; the removal is byte-identical at the defaults.

Why, measured:

* The engine was not FJ.  Upstream FJ relaxes continuous columns away and
  jumps on the integer ones; this one walked the continuous KKT coordinates
  themselves, so every point it reached carried a complementarity pattern
  (sigma) adjacent to its seed's -- exactly the 1-opt neighbourhood that is
  barren on these models.  On 22 instances x 3 arms at `-j 2` it changed no
  incumbent that mattered.
* Its two wins duplicated CLNS, 30-100x slower.
* It was dry or negative on all 11 instances of the 2026-07-30 `-j 1`
  study, which is why it had been default-OFF since.
* The portfolio was never benchmarked at `-j >= 2`, and a perfect root
  incumbent is worth +0 solved / ~2% wall (root-primal potential study,
  2026-09), so no root-incumbent lever of this kind can pay for itself.

What stayed: the serial chain (greedy completion + polish, PADM, the
alternate-seed pass, DVS, CLNS) at every thread count.  One piece of the bus
had a live consumer and survives as a plain value: padm-alt's improvement
rounds cut below padm-root's best (`PadmHeuristic::set_external_incumbent`,
fed by `padm_run_root`'s `pass_best`).

## Rounding: integer-column bug history + LPCC framing (from bilevel_rounding.h, file header)

Before integer columns were handled, the polish LP silently relaxed them
and "rounding" returned the fractional root LP point itself, which the MIP
solver then rejected -- wasting the manager's single injection.

The heuristic is the relaxation-driven recovery step of LPCC
branch-and-cut (Yu-Mitchell-Pang) recast as a root heuristic, and the
control any side-pattern generator has to beat.

## Rounding: one-sided pin detail (from bilevel_rounding.h, decode/apply)

bv == 0 on the lower side reproduces the historic [0,0] fix: lb is
already 0.

## PADM eps-optimality certificate: full argument + fire rate (from padm_heuristic.h, improvement phase)

1. The infeasibility must come from the 1st solve. The 2nd (dual) solve
   can also set INFEASIBILITY_DETECTED and break the loop, and that says
   nothing about the HPR -- hence infeasible_from_1st_.
2. The 1st model must be a RELAXATION of the bilevel feasible set. It has
   no dual columns at all (ModelBuilder::hpr builds exactly
   num_primal_vars x num_primal_constraints), so the KKT model's static
   SD / VI block -- whose rows live in the [primal|dual] space -- cannot
   appear here, and the lambda-derived localization layers that once could
   shrink it are gone. What DOES still restrict it is
   apply_padm_integrality, which imposes integrality on the certified
   integer columns for embedded instances. That is sound
   only because those columns are integral at every bilevel feasible
   point, so none is removed. Any FUTURE 1st-block restriction must meet
   the same standard: one that merely helps the heuristic (a node bound
   fixing, a heuristic-only cut) would silently invalidate this bound.
   The bound is report-only today (the PADM log line); the phase itself
   stops because the 1st model is infeasible, not because of the bound.
3. A cut must actually be in force (improvement_rounds_ > 0).

Expect this to fire rarely. Infeasibility requires
(incumbent - HPR_opt) / |incumbent| < eps, i.e. the incumbent must already
be within eps (1e-2) of the HPR optimum -- and the HPR is looser than the
tree's own root bound. Measured on the 2AP05 family: it fired once in 277
attempts, on the single instance that solves at the root with 0 nodes; the
other 23 would have needed eps between 4% and 217% (median 75%). A real
certificate, but one that appears only when the relaxation is already
tight.

## PADM improvement-round localization removal (from padm_heuristic.h, begin_improvement_round())

The round used to also LOCALIZE around the incumbent -- a relative box on
the upper-level x, or the incumbent's decisive complementarity pattern
fixed into both models, each relaxed and finally dropped by a recovery
path when it made a model infeasible. Both were removed 2026-08-10 after
the full-set benchmark the option's own docs had been asking for: on 188
instances (95 mixed-integer + 69 interdiction + 24
assignment-interdiction, root node only) the pattern was byte-identical to
plain on every instance measured -- a pure no-op -- and the box won
nothing while losing on several, worst on interdiction.

That is the expected outcome rather than a surprise. In a KKT
reformulation the complementarity pattern IS the decision, so fixing the
"decisive" pairs leaves only near-degenerate slack to search; and
restricting the neighbourhood while simultaneously demanding a strictly
better objective pushes on the very reason an improvement round already
struggles to move at all. The recovery machinery -- expand x10 twice,
then drop -- was itself the tell: a neighbourhood that has to be
dismantled to make progress is not buying locality.

Removing them also makes the eps-optimality certificate unconditional:
nothing can shrink the 1st model any more, so its feasible set is the HPR
plus the objective cut, by construction.

## PADM MIP-start feasibility elaboration (from padm_reformulation.h, impose_integrality())

The LP alternation re-solves warm off the basis the Highs instance retains
between calls, but a MIP solve cannot reuse a basis or a tree -- each
iteration is a fresh branch-and-bound. The MIP-start seed stays feasible
because the only edits between solves are to the OBJECTIVE (update_1st
rewrites coefficients; add_or_update_objective_cut only moves a rhs that
the previous point already satisfied), so the feasible set never shrinks
under it -- every re-solve therefore opens with an incumbent for pruning.

## Low-open rescue fires only on a genuine stall, not on a time-out

The low-open fallback re-runs PADM once from the scale-aware start when the
first attempt produced no point. Its old trigger was
`best_upper_bound() >= 1e40` alone, which cannot distinguish the two ways an
attempt can produce nothing:

* `MAX_PENALTY_PARAM_REACHED` -- the penalty ladder stalled. Restarting from a
  different start is exactly the remedy, and this is the case the rescue was
  written for (xuLarge).
* the attempt simply ran out of its `0.1 * TL` cap mid-solve. Here the rescue
  rebuilds the whole PADM instance and burns a SECOND full cap.

The trigger now also requires `MAX_PENALTY_PARAM_REACHED`.

Measured on `bab2_0_100` (`BEERS_PADM_DEBUG`): `attempt1 iters=0 exit=Time limit
reached`, then the rescue runs 29.7 s and also completes **zero** ADM
iterations. 59.5 s of root heuristics for nothing. Same on `bab6_0_100`
(59.0 s) and `atlanta-ip_0_100` (58.4 s). The failure is structural rather than
unlucky: a model too large to complete a single ADM iteration inside the cap
will not complete one at a different penalty parameter either.

Risk scan (11 instances): a no-op wherever attempt 1 succeeds or genuinely
stalls -- xuLarge, the family the rescue exists for, is untouched. The only
behaviour change observed anywhere is `atlanta-ip_0_100`, which times out with
no incumbent either way but now explores 1223 nodes instead of 1041, spending
the returned time on search.

## PADM penalty stall (2026-11-16)

When the 1st-block iterate ignores `stalled_penalty_stop` (3) consecutive
penalty updates, PADM used to jump the penalty straight to its maximum
(1e6) and run one confirmation phase there. Since the penalty-stall study (2026-11-16) a run that holds
no point of its own stops at the stall instead (`PadmHeuristic::stalled_out`,
reported as `MAX_PENALTY_PARAM_REACHED`, so the low-open rescue still
fires); since the PADM (alt) decoupling every stalled run stops, and the jump is gone (section
"PADM (alt) warm start" below). Reports: the pin-node-lp reports on the PADM
penalty stall and on decoupling PADM (alt) from the main run's end state
(both 2026-11-16).

**Why the alternation stalls (a documented limitation).** The 1st block
minimises F + mu x (strong-duality gap) with the 2nd-block duals fixed. When
those duals do not change between updates, the cost vector is
c(mu) = c_F - mu x g for a fixed g, and once mu x g dominates, a larger mu
only rescales a direction whose minimiser already stands. On
neos-1337307_0_100 the leader objective is the follower's: at mu = 1 the 1st
block's costs cancel to 1e-13, and for every mu > 1 they are exactly
(1 - mu) times one vector (max |c| / max |c_F| = mu - 1 on every update).
The iterate is a partial minimum at every penalty, the 2nd-block re-solve
is 0 iterations, and the stall counter reaches 3 at mu = 8 on all five
seeds (and at 1807 in the rescue from the scale-aware 225.9). No penalty
schedule moves it, so PADM cannot find a point on this instance from the
root seed; the alternate-seed run starts feasible and returns -201272 after
2 iterations.

**Why the post-jump solve could run away.** At mu = 1e6 the 1st block's
costs reach 1.57e10 against HiGHS's absolute dual feasibility tolerance
1e-7 (no cost scaling in the simplex). Rounding noise in the reduced costs
is then above the tolerance: the solve ends optimal on the scaled LP, the
unscaled check finds 5-366 dual infeasibilities, and the primal simplex
cleanup on the unscaled LP (max cost 1.57e10) chases noise. Updated and
recomputed duals disagree by up to 1e-2..1 (census print-only counters in
`HEkkPrimal::useVariableIn`), every disagreement in sign forces a
reinversion (`kRebuildReasonPossiblySingularBasis`): 14855 sign errors in
34604 iterations on seed 1, one per 2.3 pivots, as the 2026-11-15 study of the root PADM budget overrun measured. The
alpha cross-check (`updateVerify`) never fired. On seed 0 the basis from
mu = 8 is still optimal after the rescale (0 iterations); seed 3 needs 9436
iterations (1.5 s) and seed 4 11191 (7.1 s, in the attempt and again in the
rescue); seeds 1 and 2 never finish (35862 and 30154 iterations when the
clamp stops them). Since 2026-11-15 the tick clamp ends that solve at the budget
(15 work-s for nothing); before, it ran to the deadline.

**Measured.** Root census over the 326 campaign cells at `-t 300`, one
node, seeds 0-2 (`BEERS_PADM_DEBUG` plus print-only counters): the jump fired
in 1234 of 1374 root PADM run segments on 216 cells and was followed by a
new point in none. 232 of the segments held no point (64 cells). With the
stop, every root heuristic row and the root incumbent are identical on
976 of 978 cell-seeds; the exceptions are neos-1337307 seeds 1 and 2, where
root PADM ends in 1.1 s instead of the budget and the alternate-seed run,
which the spent pool used to skip, finds -201272. Panel (12 PADM cells,
seeds 0-4, paired; penalty-stall report): B&B geomean 0.994 on the 11 node-capped
or solved cells, no PADM row and no node-0 incumbent worse in 60 pairs,
neos root PADM 2.0-2.3 s instead of 17-26 s on seeds 1, 2 and 4 with the
300 s gap equal or better. Node PADM uses the same rule; on nw04-0.1 its
cheaper runs fit 10-20 node PADM runs into the pool instead of 5-9, with
the same incumbents (B&B 0.977).

**Why the penalty-stall study kept the jump for runs with a point.** Stopping every stalled
run left the persistent instance on a different warm basis. The
alternate-seed run started from it, and on OR30x250-0.25_9.dat-0 its point
was worse on 3 of 5 seeds (49280 vs 48486 on seed 1). The PADM (alt) decoupling removed that
coupling first and then the jump (next section). Scaling the penalised
costs and a dual re-solve after the jump are measured negatives
(measured_negatives.md, "PADM penalty stall").

## PADM (alt) warm start (2026-11-16)

PADM (alt), the root run from the alternate root point (the optimum of
the plain LP, the presolved model without the strong-duality rows), runs on
the same persistent PADM instance as the main root run. Until this change it
inherited whatever that run left: both blocks' bases (and the MIP start
of a MIP 1st block), the objective-cut row with its rhs, and the primal
simplex setting. Nothing of the penalty state carries over (each run is a
fresh `PadmSolver`), and the cut rhs moves only when a point is found. So
the only part of the main run's tail that reached PADM (alt) was the
bases. Now the main run records both bases after its first ADM iteration
(`Options::record_warm_state`, `PadmReformulation::save_warm_state`) and
PADM (alt) reinstalls that record before it starts (rows added since the
record, the objective cut, enter basic). Where PADM (alt) never runs
nothing changes; node PADM still inherits the instance as PADM (alt)
leaves it.

**Census** (root heuristics table, 134 campaign cells where PADM (alt)
runs, seeds 0-4, 670 cell-seeds; start candidates against the inherited
end state):

| start | PADM (alt) objective changed | cells that move | OR30x250-0.25_9 worse / better (s0-4) | PADM (alt) wall |
|---|---|---|---|---|
| main run's state after its 1st ADM iteration (**shipped**) | 7 | 2 | 3 / 2 | 60.4 vs 56.4 s |
| state at the main run's last new point | 9 | 2 | 3 / 2 | 60.0 s |
| state at the main run's start (cold on a fresh instance) | 5 of 134 (seed 0) | 5 | 1 / 0 (seed 0) | 27.6 vs 12.2 s (seed 0) |
| the end state reinstalled (refactor only, noise floor) | 5 of 20 (10 seeds, 2 cells) | 1 | 2 / 0 | - |

Only OR30x250-0.25_9.dat-0 and OR30x100-0.50_7.dat-50 move at all. Both
land on one of a few partial minima depending on the basis, and even
reinstalling the identical end basis (a fresh factorisation) moves
OR30x250's point on 5 of 10 seeds. Over 10 seeds the shipped start gives
OR30x250 mean 48759 against 48760 (4 worse, 5 better) and OR30x100_7
27204 on 9 seeds against 5 (4 better, 0 worse). No start kept OR30x250 on
4 of 5 seeds; the shipped one is the start that reads nothing past the
main run's first iteration.

**Effect.** Panel base vs the start (10 cells, seeds 0-4, `-t 300`,
campaign node caps): B&B geomean 0.996, non-alt controls (nw04, cap6000,
air04) identical trees 15/15, neos-1337307 PADM (alt) -201272 on 5/5,
OR30x250 node-0 incumbent worse on 3 and better on 2 seeds, final primal
worse on 2 and better on 3.

**Then the jump went.** With PADM (alt) decoupled, stopping every stalled
run leaves every PADM (alt) row identical (670/670 cell-seeds of the
census). Panel against the decoupled start (15 cells, seeds 0-4): B&B
geomean 0.993, no PADM row and no node-0 incumbent worse in 75 pairs.
nw04-0.100000's root PADM falls from 12.2-14.8 s to 3.9-4.8 s (work
3.21e9 -> 1.45e9 ticks) with the same point. air05-0.500000 does 2
iterations less per root run; its 300 s primal and gap move both ways
(worse on 3 of 5 seeds). square47 and square41 never stall (their root
PADM ticks are identical).

## PADM root-mode default sweeps (from beers/app/RunBeers.cpp, option defaults)

padm_mode default 3 (objective-cut improvement rounds): mode-1 points are
barely feasible and rarely prune; mode 2 lands within a few percent of the
optimum for ~2 extra ADM iterations; mode 3's rounds re-solve off warm
bases and get within a fraction of a percent at the same wall cost -- see
the sweeps in the padm-root commits.
# Staged from kkt_reformulation.h -> heuristics.md

## PADM 1st-block integrality: default, no knob (decision 2026-08-04) (from kkt_reformulation.h, apply_padm_integrality)

User decision 2026-08-04: a heuristic exists to produce FEASIBLE points, and implied binarity of the leader BUDGET polytope does not survive into PADM's 1st-block polytope (the HPR couples x to the follower rows, plus objective cuts / trust regions cut it further), so explicit integrality is the only mechanism that delivers integer-feasible linking vars -- at the price of a small MIP per 1st-block solve, warm-seeded with the previous iterate (see impose_integrality).

## Effective KKT bounds for every heuristic LP; greedy dual selection (2026-10)

The heuristics build their LPs in the ORIGINAL KKT space, so they never saw
anything presolve proved.  Now, at the first hook call of a solve, the MIP
core maps the presolved column boxes back to every original column through
the affine postsolve map (`HighsMipSolverData::computeEffectiveOrigBounds`)
and publishes them (`HighsCallbackOutput::effective_col_lower/upper`) while
complementarity pairs are alive; `KktHeuristics::adopt_effective_bounds`
intersects them with `model_`'s bounds once.  PADM (both blocks), DVS (plp_,
dlp_, elp_), greedy (leader box, follower LP, HPR seed model) and the rounding
polish build from that EFFECTIVE box.

* Only FORCED recoveries become pins: removedFixedCol and the equality
  substitutions.  A CHOSEN fixing (fixedColAtLower/Upper/Zero -- e.g. a
  retired pair's mu, emptied of its row and fixed at 0 by cost sign) is NOT a
  bound of the original feasible set and keeps the original bound.  Getting
  this wrong produced 12795 false dual pins on sing44_0_100, violated by up to
  3.1e5 by gate-accepted points (internal/presolve_ownership_brief.md).
* Greedy ships its own follower LP's reduced costs as KKT duals.  With the
  effective follower bounds in that LP those reduced costs can leave the
  effective dual box, so `BilevelGreedy::finish_duals` checks them (beyond the
  gate's own tolerance) and `select_duals` solves the dual LP of the ORIGINAL
  follower LP at the candidate's leader over the effective dual box --
  complementarity-restricted, zero objective, guarded by an exact value check
  against the follower LP's optimum.  Any follower-optimal y and any optimal
  dual are complementary, so the selected dual ships with LP1's y.  Measured
  on espresso at HEAD: 4 candidates violate, 3 selected, 1 numerical fallback
  (atlanta-ip, 2.3e-5), 0.25 s of selection LPs in total.
* The M_v caveat below still binds: the effective box intersects with
  `model_`'s bounds, which may carry the optimality-valid M_v; every
  heuristic output stays a candidate that the gate re-certifies.

## PADM's 2nd block adopts the KKT model's dual column bounds (2026-08-25) (from kkt_heuristics.h, apply_padm_dual_bounds)

PADM's 2nd block IS the lower-level dual block -- `dual_lower_level_native`,
same `InstanceData`, offset 0 -- but it is built FREE-RANGED, while `model_`
carries a whole family of committed dual-column facts by the time the
heuristics run:

* LL presolve's dual-side ZERO PINS: dead rows, released bounds,
  duality-fixed opposite sides, elastic lambda 0-pins (`apply_dual_side`) and
  C1.d dominated bounds, BOTH sides (`apply_dominated`);
* FINITE upper bounds: `derive_and_apply_lambda_bounds` (closed form),
  `enable_sd_exact_mode`'s
  oracle column bound.

Each says the model keeps ONE dual representative and drops the others. Left
free, the alternation converges to whichever one its own LP lands on, and the
candidate is then rejected at the user-solution gate on a dual bound
violation. `repairAtFixedPrimal` can often rebuild it, but not always -- its
closure guard refuses on some models -- and it is not free either.

The fix is a WHOLESALE bound copy at PADM-build time, not a replay of the
presolve appliers. Replaying covers only the zero pins, and the appliers have
side effects (they double-count the presolve statistics and re-decide the
C1.d skips against the other model's bounds, i.e. reintroduce the very
disagreement being closed). Applied as an INTERSECTION so it can never loosen
a bound -- in particular never clamps an `=`-row lambda the KKT model leaves
free. Ordering is safe by construction: every source runs in `build_model()`
(the facts table of `derive_dual_facts()`, which the dual block is created
from) or the solver setup phases, all before `Highs::run()`, hence before any
PADM instance is built in the root callback.  (The C3 stationarity ubs used to
be one more source; they now live in HPresolve, so they reach the heuristics
only through the effective KKT bounds below.)

SOUNDNESS SCOPE: the capacity/SD-exact `M_v` is optimality-valid, not
globally valid -- it retains an optimum, not every KKT point. Acceptable here
ONLY because PADM's output is a candidate `addIncumbent` re-certifies. Do not
reuse this copy where the duals must be valid at every KKT point.

Measured (`BEERS_DETERMINISTIC=1`, sequential, pinned binary + .so, TL 300):

* `OR30x250-0.25_9.dat-0`: 7 injections carried a pin violation and each one
  had to be rescued by the repair LP; now 0 violations and `usersol-repair`
  7 -> 0. Primal 48445.55 -> 48438.70.
* `OR30x500-0.25_2.dat-50`: 6 -> 0 violations, `usersol-repair` 1 -> 0, same
  primal.
* `tree-50_1-5-5_007` -- the case the GENERALIZATION exists for: the miss is
  a finite `M_v` bound, not a pin (`0 LL-presolve pins`, max 1), and the
  repair LP is unavailable (`closure guard refused`), so the candidate was
  discarded outright. Adopting 98 of 336 bounds (49 pins + 49 finite ubs)
  removes the rejection; P-D integral 0.887 -> 0.883, same optimum, same tree.
* Root PADM trajectory (`iters`/`penalty_updates`/`improvement_rounds`) is
  unchanged on every instance measured: the bounds change which dual
  representative is reached, not how.

Known cost, and the reason this is an empirical question rather than a free
win: restricting the dual block CAN cost PADM a point. On
`neos-4722843-widden_50_50` node run 3 used to produce an incumbent of 9997
and now produces nothing. Net zero there -- that candidate was rejected by
the gate anyway (`bound = 200`, `no dual completion within the tolerance`) --
but the mechanism is real.

NOT covered: `cmflsp50-24-8-8_0_100`'s violation is a `[greedy-root]`
candidate against a finite lambda ub (max 2829.8), i.e. the same bug class on
the GREEDY side. Greedy's dual shift aggregates the C1.d dominated
multipliers onto their witness lambdas but nothing tells greedy about the
finite bounds. Open.

## C1.d in greedy: ONE dual aggregation, both sides (2026-08-27) (from bilevel_greedy.h, extract_duals)

LL presolve rule C1.d is **dual-variable AGGREGATION**. A dominated follower
bound and its witness row both constrain `y_j` from the same side, and because
the witness row is a **singleton in `y`**, both of their duals live in exactly
ONE stationarity row -- the same one. They are one degree of freedom there, so
the KKT model aggregates them: it pins `mu := 0` and keeps `lambda_r` as the
single representative.

The direction is forced, not chosen. `mu > 0` requires the BOUND tight,
`lambda_r > 0` requires the ROW tight, and domination gives bound-tight =>
row-tight but not the converse. So mass can always be absorbed
`mu -> lambda`, never reliably back.

Each consumer meets that aggregation wherever its own structure allows:

* **KKT model** -- owns the dual columns, so it aggregates at construction
  (the pin). Nothing else to do.
* **PADM** -- its 2nd block IS the dual model, so it adopts
  the model's dual column bounds wholesale and it solves the AGGREGATED dual
  from the start. Needs nothing side-specific (verified: 2497 of 2497 lb pins
  adopted on `neos-934278_0_100`).
* **greedy** -- solves a PRIMAL follower LP and reads duals off reduced costs,
  so it solves the DISAGGREGATED dual and must be aggregated afterwards. That
  is what greedy's dual shift does, in `extract_duals`, in ONE loop
  over both sides.

### The single form is derived, not assumed

With stationarity written `D^T lambda - mu_lb + mu_ub = d_l`, column `j`'s row
receives, on the two sides,

| side | before | aggregate to |
|---|---|---|
| lb | `a*lambda_r - mu_lb_j` | `lambda_r' = lambda_r - mu_lb_j/a` |
| ub | `a*lambda_r + mu_ub_j` | `lambda_r' = lambda_r + mu_ub_j/a` |

-- **opposite** signs, because `mu_lb` and `mu_ub` enter stationarity with
opposite signs. The witness coefficients are opposite too: a `<=`-normalised
row `a*y_j + C_r x <= rhs` bounds `y_j` from BELOW only when `a < 0` and from
ABOVE only when `a > 0`, and that sign is what put the row on its side in the
first place. The two flips cancel, and both sides come out as

    lambda_r' = lambda_r + mu_j/|a| ,   mu_j := 0

which is the single statement the loop implements. This is an identity, not an
analogy -- and the resolve in `build_follower` **checks** each witness
coefficient's sign against the block its dual index names, dropping a
disagreement rather than aggregating it, so the unified loop cannot silently
paper over a hand-over bug.

WHY IT IS EXACT, not a tolerance-grade repair. Column `j`'s row is unchanged by
construction, and a witness row is a SINGLETON in `y`, so no OTHER column's row
moves. `mu_j >= 0` and `|a| > 0` make the shift `>= 0`, so
`lambda_r' >= lambda_r >= 0`. Complementarity survives by the same collapse on
each side: a strictly positive shift needs `mu_j > 0`, which pins `y_j` to the
dominated bound, and feasibility of row `r` then closes the detection chain
onto equality --

    lb   y_j >= t(x)/a >= t_hi/a >= lb_j = y_j
    ub   y_j <= t(x)/a <= t_hi/a <= ub_j = y_j

-- both giving `a*y_j = t(x)`, i.e. row `r` TIGHT, so `lambda_r' > 0` is
allowed on it. `mu_j = 0` makes the shift a no-op.

THE ONE ASYMMETRY is room under the model's own `lambda` ub, and it is spent in
`apply_dominated`, not here. A witness ub that is `+inf` or GLOBALLY valid needs
no argument -- `lambda'` is itself a KKT dual, and such a bound holds at every
KKT dual. A REPRESENTATIVE-valid one (the closed form `M_r = dl_j/a`) is
admitted on the **ub** side behind `absorption_certified()`, which is exactly
the predicate that `lambda_r + mu_ub_j/a <= M_r`; on the **lb** side that
certificate's derivation yields the OPPOSITE inequality, so `apply_dominated`
refuses representative-valid lb witnesses outright instead of reusing it. Every
entry that reaches this loop therefore has room, by one route or the other.

### What the ub side used to do, and why it stopped

Until 2026-08-27 the ub side was the dominated-bound release: open the
dominated bound to `+inf` in greedy's private LP, which makes the discarded
multiplier structurally unreachable. That is sound -- the witness row is in the
LP and `solve_follower` fixes every leader column inside the box the
certificate was proved over, so `y_j <= ub_j` still holds at every feasible
point and the optimal VALUE is untouched.

THE RELEASE AND THE AGGREGATION ARE NOT EQUIVALENT, and that is the whole
reason to prefer one:

* the release changes greedy's **LP** (the bound is gone), so the simplex can
  land on a different vertex and greedy can return a different PRIMAL
  candidate;
* the aggregation leaves the LP untouched and changes only the duals it hands
  back.

The lb side never used the release, and the reason is a measurement, not a
symmetry judgement. Opening the dominated LOWER bound is equally SOUND -- with
`a < 0`, `t(x)/a >= t_hi/a >= lb_j` at every leader point in the box, so the
row keeps `y_j >= lb_j` by itself and the minimisation stays bounded. It is
what a variable SITS ON that makes it expensive: a follower variable normally
sits at its lower bound, so removing it moves the vertex.

| open the lb instead | before | after |
|---|---|---|
| `ex9_0_100` | 29.5s, greedy-root 81.0 accepted, 0 nodes | 62.9s, **greedy-root finds nothing in 30.7s**, 1 node |
| `ex10_0_100` | 106.1s, 0 nodes | 177.3s, 1 node |

An upper bound on a follower column is usually PRESOLVE-DERIVED (the
model-intrinsic ub is `+inf`), so releasing it restores the modeller's own
formulation and `y_j` at its UPPER bound is the rare case -- which is why the
ub release cost so much less than the lb one would have. But "less" is not
"nothing", and the release was ALSO measured to be the coarser perturbation on
the channel where both were available: on the `round-cand` channel below it
re-rolled node counts the aggregation left identical to the do-nothing arm.

### MEASURED, when the ub side switched (2026-08-27)

`atlanta-ip_0_100` is the case the ub side exists for, and the aggregation
covers it exactly as the release did -- the duals are corrected BEFORE
injection, so the user-solution repair LP never fires:

| `atlanta-ip_0_100` | `usersol-repair` | repair LP iters | time | nodes | greedy-root |
|---|---|---|---|---|---|
| alignment OFF | 1 | 7581 | 11.01s | 0 | 81.2482 accepted |
| ub RELEASE (old) | 0 | 0 | 10.96s | 0 | 81.2482 accepted |
| ub AGGREGATION | 0 | 0 | 10.96s | 0 | 81.2482 accepted |

(`BEERS_LAMBDA_CLEANUP_STATS=1`, pinned binary + `.so`. The two OFF arms agree to
the iteration, which is what shows the mechanism is the thing being measured.)

122-instance check against `lb-shift-300` (`--jobs 3`, `-t 300`, same setting as
the baseline; restricted to instances that RAN TO COMPLETION there, so
wall-clock load cannot change the result) -- 92 ub-only, 9 both-sides, 11
lb-only, 10 non-firing controls:

* **0 objective disagreements**, worst relative deviation `1.2e-12`. 0 status
  changes; all 122 Optimal in both arms.
* **121 of 122 node counts IDENTICAL.** The one change is
  `nursesched-sprint02_0_100`, 702 -> 378 nodes and 53.1s -> 40.9s -- i.e. an
  improvement, on the one instance already documented as a lottery draw.
* **0 of 122 greedy-root candidates changed** (objective or acceptance). This
  is the prediction the framing makes and the reason to prefer the aggregation:
  restoring the presolve-derived ub into greedy's LP did NOT move the vertex
  the simplex lands on, on any instance where it fires.
* Timing is flat and the residual is measurement noise, established by
  components the change CANNOT touch. Geomean new/base of the solver's own
  `Timing`: ub-only 1.011, both 1.045, lb-only 0.995, **controls 1.016** --
  the controls, where C1.d never fires, move as much as the ub group. Medians
  are 1.000 everywhere except the controls (1.011). The root-LP time ratio over
  all 122 -- a component with no path to this change -- has geomean 1.004, p95
  1.068 and max 1.333, which is the noise floor; the two largest ub-group
  movers, `ex10_50_50` (+6.6s) and `ex9_50_50` (+2.6s), are +6.8% and +15.6%
  ROOT LP at identical node counts, i.e. entirely inside it.

Structural check of the unified loop on all 26 both-sides-fire instances
(`BEERS_GREEDY_DEBUG=1`): on the 19 where greedy is enabled, the armed count
equals the committed pin count EXACTLY -- 43k entries in total across both dual
blocks, `neos-4722843-widden_0_100` alone contributing 36955 (2743 lb + 34212
ub) -- so the per-entry sign check never dropped anything. The derived
invariant (`a < 0` on every lb witness, `a > 0` on every ub witness) holds
universally in practice. The other 7 are `[greedy-root] disabled` by the
UL-rows-containing-LL-variables gate, so greedy never runs there at all.

### The lb side, when it landed (2026-08-26)

MEASURED (`BEERS_DETERMINISTIC=1`, sequential, pinned binary + `.so`, TL 300,
`-r lp-lp -j 1`), the case this exists for:

| `sing326_0_100` | greedy-root | time | nodes |
|---|---|---|---|
| C1.d ub only | 7717674.8012 accepted | 12.14s | 0 |
| \+ C1.d lb, nothing on the lb side | 7717674.8012 REJECTED (`bound = 2.232e+04`) | 151.11s | 15 |
| \+ C1.d lb \+ lb release | 7717674.8012 accepted | 11.81s | 0 |
| \+ C1.d lb \+ lb aggregation | 7717674.8012 accepted | 12.10s | 0 |

Greedy finds the EXACT optimum in all of them; the second row throws it away.
`repairAtFixedPrimal` does run there and gets a stationarity residual of 0, but
the re-derived point misses the gate by `bound = 1.277e-06` / `row = 2.624e-06`
-- just over `mip_feasibility_tolerance` -- so the rescue fails and the
candidate is discarded. 2546 lb pins are involved on that instance.

| | ub only | \+ lb, nothing | \+ lb \+ release | \+ lb \+ AGGREGATION |
|---|---|---|---|---|
| `sing326_0_100` | 12.14s / 0 | 151.11s / 15 | 11.79s / 0 | 12.10s / 0 |
| `sing44_0_100` | 12.15s / 0 | 19.48s / 0 | 12.63s / 0 | 13.07s / 0 |
| `ex9_0_100` | 28.50s / 0 | 28.78s / 0 | 61.46s / 1 | 28.64s / 0 |
| `ex10_0_100` | 104.55s / 0 | 100.61s / 0 | 177.28s / 1 | 103.22s / 0 |
| `nursesched-sprint02_0_100` | 20.85s / 126 | 50.56s / 702 | 105.39s / 2312 | 52.28s / 702 |
| `lotsize_0_100` | TL / 96210 | 3.05s / 1505 | 3.05s / 1505 | 3.13s / 1505 |

THE CONTROL THAT MATTERS, because the obvious one is misleading:
`bilevel_greedy=off` on the lb arm gives 142.23s / 15 nodes, which reads like a
search regression no heuristic change can touch. It is not. `bilevel_greedy=off` on
the UB-ONLY arm gives 303.77s TIME LIMIT at a 32% gap / 36 nodes -- the ub-only
arm's 12s close is ENTIRELY greedy's candidate too. Against that control the
C1.d lb rule IMPROVES the search on this instance (303.77s TL -> 142.23s
optimal); what it cost was the heuristic. Never read a `bilevel_greedy=off` number on
one arm as a statement about the other.

### The second channel: greedy's duals are read even when its candidate is not injected

Neither side is a strict improvement, and the reason is structural.
`polish_candidate` re-assembles EVERY candidate into a KKT vector and hands it
to `BilevelRounding::run`, whose sigma decode reads the DUAL entries to choose
a side per complementarity pair. So changing which optimal dual greedy returns
changes the point `round-cand` produces -- at an unchanged objective -- and
therefore changes the tree, on instances where greedy's own candidate is never
injected.

`nursesched-sprint02_0_100` is that case, and it also shows how little it
means. Its dual bound is 1089.5 = the optimum from the root LP, so the whole
tree is a hunt for a complementary point at that value and its length is close
to a lottery draw. Node counts for the SAME optimum, all deterministic:

| | ub only | \+ lb, nothing | \+ lb \+ release |
|---|---|---|---|
| default | 126 | 702 | 2312 |
| C1.d greedy alignment OFF | 126 | 378 | 378 |
| `bilevel_greedy=off` | 2058 | 2812 | 2812 |

Turning greedy OFF on the ub-only arm costs 126 -> 2058 nodes by itself: a
bigger swing than anything C1.d's lb side or the aggregation does. Read the
columns, not the rows -- and do not attribute a node-count change on this
instance to any of these knobs. The bottom two rows being identical across the
right-hand columns (`378`/`378`, `2812`/`2812`, to the node) is the check that
this change has exactly ONE channel: greedy's duals. Nothing else in it is
observable.

## Injection acceptance: the verdict, not the receipt (2026-08-26) (from kkt_heuristics.h, inject_best / heur_proves_optimal)

`setSolution` only RECORDS a point. The verdict -- `solutionFeasible`, then
`repairAtFixedPrimal` if only the dual block is wrong, then `addIncumbent` --
used to run in `HighsMipSolverData` AFTER the callback had returned, with no
signal back. Reading its `kOk` as "accepted" cost two things:

* `inject_best` stopped at the first candidate it offered. If that one was
  later discarded, the single injection was spent and every better candidate
  behind it was lost -- and the report table's `*` claimed it had been used.
* `heur_proves_optimal` short-circuited the remaining root heuristics on a
  candidate that merely REPORTED an objective at the root dual bound. On
  `biella1_0_100` the "(root bound attained: remaining root heuristics
  skipped)" line printed immediately before the rejection warning for that
  very point: PADM, the greedy sweep and the polish were abandoned for a
  point that was then thrown away.

Fix: `HighsCallbackInput::trySolution` -- the solver installs a certification
hook for the duration of a user-solution query, so the callback can put a
candidate to the REAL gate while it can still act on the answer. A rejected
point is disarmed and costs nothing; the next candidate still gets its turn.
The verdict covers certification (feasibility + dual re-derivation); the
incumbent gate still runs afterwards and may decline a certified point for
not improving, which no later candidate could fix anyway.

What the fix deliberately does NOT do is PREDICT the answer by checking the
candidate's bounds and rows here. That would discard exactly the candidates
`repairAtFixedPrimal` exists to rescue: a heuristic that solves the follower
on its own returns whichever dual basis its LP landed on, which need not
respect this model's dual-side pins, and is accepted after re-derivation.
The two gates that ARE applied up front -- integrality and the `lin_sd`
exactness check -- are primal, out of any repair's reach.

Measured (`BEERS_DETERMINISTIC=1`, sequential, pinned binary + .so):

* `biella1_0_100`: baseline skipped padm/greedy-sweep/round-cand and starred
  a `greedy-root` point it then rejected. Now the rejection is seen first, the
  short-circuit does not fire, all five lanes run, and no lane is starred --
  because none was taken. Same optimum, same 489 nodes, 7.3 s -> 8.1 s (the
  cost of the work that used to be skipped for nothing).
* `tree-50_1-5-5_007` with PADM's 2nd block left free-ranged (a setting
  removed 2026-11-19; the block's dual bounds are always applied now), so
  PADM's duals violate the model and
  the closure guard refuses the repair): baseline starred the rejected
  `padm-root` 30.0 and stopped. Now `padm-root` is rejected and `round-relax`
  49.0 is offered and certified -- the second candidate gets the turn the
  burned slot used to deny it. Same optimum 24, same 547 nodes.
* Exposure is small by design: on the 434-instance baseline only
  `biella1_0_100` produces a user-solution rejection at all, the repair having
  absorbed the rest. This is graceful degradation for a bug class that has
  now bitten four times, not throughput.

## Root PADM opens LOW; scale-aware is the fallback (2026-08-09) (from kkt_reformulation.h, padm_run_root)

The scale-aware penalty (several doublings above the standalone start, balanced against the objective scales) buys fast feasibility -- it crushes the complementarity products immediately -- at the cost of freezing the first basin the warm seed sits in. Measured 2026-08-09 (root-only probes, 95 mixed-integer + 45 interdiction-family instances): opening LOW instead reaches far better basins on interdiction-type models (rndgraph root gaps 411% -> 0.7%, 1338% -> 13.5%) and is neutral-to-better on 93/95 mixed-integer instances; its one failure mode is a cheap, detectable stall. So the root run opens at the standalone value 1 and keeps the scale-aware value as the fallback; a user -Q value pins both. Node runs keep the scale-aware start (node LP re-seeds are genuinely near-complementary, where the low-penalty ramp would only stall).

## Low-open stall rescue: measurements (from kkt_reformulation.h, padm_run_root)

At the low opening penalty the warm-seeded iterate can fail to move at all; the stall escalation then gives up after ~8 iterations without a point (until 2026-11-16 it first jumped to the max penalty for a confirmation phase, ~10 iterations; see "PADM penalty stall") (measured: xuLarge1000-2/-10; MAX_PENALTY_PARAM_REACHED is the measured signature, but any no-incumbent exit gets the retry). The failed attempt poisons the persistent instance: re-solving on it at the scale-aware penalty reproduces the stall (warm simplex) or hits numerical trouble (barrier, or after clearSolver) -- all measured -- so the problem is rebuilt outright. The rescue gets the FULL original cap: rebuild + first cold MIP solve already exceed typical leftovers on the largest instances (measured: half-cap rescues finished 0 iterations). Only stall instances pay the overrun (~1.5x cap total), clamped against the remaining B&B budget.

## Node-PADM localization removed 2026-08-10 (from kkt_reformulation.h, padm_run_node)

The node-pattern localization that used to fix the node point's complementarity pattern was removed 2026-08-10 after a 188-instance A/B measured it byte-identical to plain. With it went the never-recover policy and the catch-block unrestrict, so nothing a node run does can leave the shared persistent instance restricted -- the invariant retained in the code comment.

## Node-heuristic dry-streak latch and combined pool (from kkt_reformulation.h, node_heur_* members)

What the code does (checked 2026-12-15): node PADM is the only built-in node heuristic, and it has two node budgets. Its own cumulative pool is 5 % of the B&B limit (`HeuristicBudget::node_pool`), and each run gets what is left of it (`heur_budget(node_pool - spent, 1)`). The combined gate `kNodeHeurPoolFrac` = 2 % of the limit reads node PADM's spend alone (`HeuristicManager::node_heur_wall`, effort seconds under `BEERS_DETERMINISTIC` despite the name). No run starts once 2 % is spent, so the last run can take up to 5 % minus what was spent before it. User node heuristics have their own 5 % pools and read neither.

On most instances the node heuristics never improve the incumbent (repo measurement: +1 solve in a 59-instance family) yet each kept burning its 5%-of-TL wall pool, adding several seconds of pure overhead (historically mis-charged to "root heuristics") -- hence the latch after a configurable number of consecutive dry Dive passes. The combined pool: on interKP the node PADM finds the optimal incumbent in its first ~1 ms run, so a small shared pool keeps that early win while capping the dry-run tax.

## ONE completion engine (2026-09-15; LP2 and the SWEEP deleted 2026-09-18) (from bilevel_greedy.h)

There used to be two engines doing the same LP. `greedy_compute_root(COMPLETION)` called `solve_follower` on the persistent follower model at the root leader; the follower completion's LP1 called the SAME `solve_follower` on the SAME model at the SAME leader. The only thing the second added was LP2, a tie-break over the follower's optimal face. They were merged into one engine: one follower LP, with LP2 conditional.

**LP2 shipped OFF (2026-09-15) and is now DELETED (2026-09-18).** Over 19 instances the counters totalled `lp2_fired=9, lp2_rescued=0, lp2_improved=0`: nine fires, no candidate changed (re-measured after the default flipped: 29 completion traces, `lp2_fired=0` throughout, and no objective anywhere in the set moved) -- neither a UL-infeasible vertex rescued nor a feasible one improved. What the merge bought is the paragraph above (one engine, one follower LP) and the deleted re-solve below; LP2 was never measured to be worth its LP, so the switch and its whole elastic-model machinery (uniqueness and value-function tolerances, the leader objective and the warm start of LP2) are gone. The lazily-built HPR fallback seed is what survives from that family (always on; its switch was removed 2026-11-19).

**What the merge removed.** A whole engine (`run_follower_completion` / `try_leader` / `fc_compute_root` / `fc_candidate`, the `fc-root` report row and its enable, gated-only and minimum-time switches) and, on every completion, a follower RE-SOLVE: the old code certified its duals with a second `extract_duals` solve at the same leader, which on a degenerate follower could land on a different optimal vertex and then had to be detected and repaired. The duals now come from LP1 directly, so primal and dual provably come from one solve.

**The coupling gate DISABLES greedy above its threshold.** The coupling threshold (0.10, `coupling_max`) is the
share of all rows that are upper-level rows containing lower-level variables; above it, greedy-root
does not run at all. The gate rests on "an ARBITRARY follower completion cannot satisfy the coupling
rows", and the 434-instance attribution priced it: above 0.10, across 103 instances, `greedy-root`
cost **1007.2 s** for 81 points found, **1 survival and 0 proven optima**, while `padm-root` took
284.6 s for 75 survivals and 35 optima.

**HISTORICAL (the path is DELETED, 2026-09-18).** There was briefly a second threshold
(0.15), which only ORDERED: above it the completion still ran but
PADM went first. It became unreachable the moment the gate at 0.10 disabled greedy outright --
greedy cannot be ordered after PADM above 0.15 if it is off above 0.10 -- and was removed. The
chain now has ONE order. The isolation that justified the ordering is kept below because it is
still the clearest record of how the quality gate and the chain order interact, and of the
`neos-933966_50_50` mechanism; it is NOT a description of shipped behaviour.

| arm | `padm-root` | `padm-alt` | objective |
|---|---|---|---|
| pre-merge tip (no completion at all) | 7.10 s | **25.45 s -> 12320** | 12320 |
| greedy first, existence-only point test | 3.11 s | 3.37 s | 484405 |
| greedy first, QUALITY point test | 6.82 s | 6.95 s | 484405 |
| PADM first, existence-only point test | 7.13 s | 17.46 s | 484405 |
| PADM first, QUALITY point test | 7.14 s | **25.63 s -> 12320** | 12320 |

Read down the third column. The quality gate is what lifts PADM's CAP -- 3.11 to 6.82 and 3.37 to 6.95 -- but a PADM warm-started off greedy's 484405 (and objective-cut at it) then stops on its own around 7 s having found nothing, so the extra allowance buys nothing. The ordering is what lets PADM run with NO greedy seed, and that cold run is the one that works; it reproduces the pre-merge tip's timings almost exactly, which is the point -- the shipped configuration gives PADM back the run it used to have and keeps greedy's point as a fallback. Reverting the order gate to a disable would recover 933966 and throw 934278 away.

Today neither arm applies to `neos-933966_50_50`: its coupling is 0.259, so the gate disables greedy outright and PADM runs with no seed at all -- which is what produced 12320 in the first place, and it still ships 12320 (verified 2026-09-19, TIME LIMIT, 241 nodes). The ordering was solving a problem the gate now prevents.

Over the 19-instance set the pair was **+1 against the pre-merge tip (934278, `inf` -> 468435) and +6 against `origin/bilevel`, with 0 losses**; every other objective and every other node count is identical to the tip's.

## The polish sits with greedy, ahead of PADM (2026-09-19) (from kkt_heuristics.cpp, RootHeuristicPass)

`round-cand` re-optimises the leader objective over a candidate's own
complementarity pattern. Measured over the full curated set, by producer:
**greedy 461 candidates -> 331 improved (~21% median gain); PADM 384
candidates -> ZERO improved, ever.** The mechanism says that stays zero --
PADM's primal block already optimises the leader objective over (x,y) with
the duals held fixed, so its point is already leader-optimal on its pattern
and the polish re-solves an LP whose answer is its input.

So the polish runs immediately after greedy's completion, on the candidate
just produced, at every site that produces one -- the primary pass and the
alternate-seed pass. There is no end-of-chain polish.

**This is a behaviour change, not a tidy-up: the polished point is what PADM
sees.** Two consequences, both intended:

* `have_point()` sees the polished objective, so `min_cap` hands PADM the
  pool leftovers rather than the whole remaining budget when greedy plus
  polish is already good enough.

  **NOT the objective cut, and not the warm start.** Both are built from
  `greedy_seed_obj_` / `greedy_seed_xy_`, which are assigned from the RAW
  greedy candidate and never promoted from the polish. On `eil33-2_0_100`
  the polish produces 817.26287837556 in 0.18 s and PADM is then cut at
  1105.3076 -- 35% looser than the point already in hand -- warm-started
  from the 1105 point, and spends 0.13 s re-deriving 817.2629. Promoting
  the scalar objective is a one-line change and is sound (a tighter cut on
  a feasible point is valid even if PADM starts elsewhere); promoting the
  warm start needs a `full` -> `(xy, duals)` split, because
  `polish_candidate` fills only `full`.
* a polished point has a SMALLER gap to the root dual bound, so `have_point()`
  is likelier to hold, and `min_cap` then hands PADM the pool leftovers rather
  than the whole remaining budget. That is the design: **if greedy plus polish
  is already good enough, PADM gets less effort.** Greedy only runs at coupling
  <= 0.10, so this cannot fire on the coupling-heavy models where PADM is the
  only producer.

Visible on `eil33-2_0_100`: the polish turns greedy's 1105.4181 into
817.2629 -- the value `padm-root` independently finds, and which it previously
never got to see, because the polish ran after it and only ever received an
already-better point.

**PADM is never SKIPPED by this.** `run_padm_primary` returns early only on
`stopped_at_bound || chain_stop`, and `chain_stop` needs `heur_spent_ >=
heur_pool_` AND `have_point()` -- while the polish does not charge
`heur_spent_` at the default. So the polish can flip `have_point()` without
contributing to the over-budget half: its only reachable effect is to SHRINK
PADM's cap through `min_cap`. On `eil33-2_0_100` `padm-root` runs anyway and
re-derives the polish's own 817.2628784 to `d_best=3.4e-12`.

**One call per candidate, at the point of production.** The polish is handed
the greedy candidate that was just built, rather than scanning the candidate
vector. That removes the two pieces of scaffolding the reorder originally
needed -- index windows, so a later call would not re-polish an earlier one's
candidates, and a producer gate, so it would not polish PADM's. Both were
artifacts of scanning; PADM's candidates are simply never passed, and nothing
is ever seen twice.

It also removes the class of bug the windows created: they coupled
correctness to push ORDER, which is how `padm-root` came to sit in a window
that never opened on instances with no SD alternate seed, silently voiding
the ablation that polished every candidate, not only greedy's. That switch is deleted -- with the
call sites choosing what to polish, there is nothing to gate.

Call sites: the primary greedy completion and the alternate-seed completion.

Expect `round-cand`'s `found` count to RISE in attribution without `survived`
moving much. That is not the lane improving; it is the lane finally being
measured against its real input.

## The polish cap on the honest clock (2026-11-16)

The polish cap is 5 effort seconds of the clock it was sized on, now
5 x 1.086 (`kPolishScanRatio` in `polish_candidate`). Since the auxiliary-LP clock change the
polish LP (presolve off) books its PRICE / CHUZC / CHUZR scans too, so the
same solve books more work. 1.086 is the polish's median honest / old
ratio over 189 root polish runs (2026-11-16 root census, 326 campaign cells,
seed 0; p10 1.038, p90 1.150).

Why it moved: air04_0_100's polish needed 4.66-4.98 old-measure work-s of
its 5; with the scans (x1.080-1.084 on that LP) it stopped at 5.0 on 5 of
5 seeds and lost the root incumbent (56628-56643 -> none), and with it the
time-limit incumbent (gap 1.42-1.95 % -> 2.07-5.95 %). irp_0_100 lost its
polish row too (no effect on its incumbent, PADM's point is better). The
polish LP books 4.85e8 ticks per wall second (median, 19 runs over 0.2 s),
so the 5 work-s cap is 1.7-2.5 s of wall on these LPs.

With 5 x 1.086 (2026-11-16, `-t 300`, seeds 0-4; P2 17 cells with the factor
as a screen knob, P3 the shipped build on 10 of them): air04's polish and
root incumbent are back on seeds 1-4 (gap 1.42-1.95 % again); seed 0 needs
5.447 honest work-s and still stops, 13 iterations short. No incumbent at
the root or the limit is worse on any run; the control trees are identical
(35 of 35, B&B 1.005, layout) and no polish runs longer than 2.1 s of wall
outside the three cells whose polish already ran 4.4-14.3 s at its cap
before (jarama, supportcase12, square41: 4.5-15.3 s now, the 8.6 % more
work it is allowed). The other pools keep
their constants: the root chain pool decided no root differently on any of
the 326 cells, and node PADM is charged in PADM's own measure, which the
auxiliary-LP clock does not touch (determinism.md, "Size effort budgets
from deterministic quantities only").

## Leader-lifted second seed (2026-12-01)

**Twins.** A leader primal column x and a follower primal column y are
twins when their KKT columns are identical (the same rows, bitwise the same
coefficients, at least one row), they have the same leader cost and the
same integrality type, and the follower cost of y is 0. The roles come from the
instance layout (leader columns first), never from names. In the
satellites family each twin pair sits alone in a row `x + y - s = 0` with
leader cost 0 on both. `HeuristicFacts::leader_lift` finds the twin classes
once per solve: the cost-free follower columns are keyed by an
order-independent hash of their entries (no allocation per column; nothing
more happens on a model without them), the leader columns are matched
against those keys, and only a matching pair is compared exactly. A class
holds every leader and every follower column of one identical column.

**The lifted point.** Each follower twin's value moves onto the leader
twins of its class, as far as the effective boxes allow: y goes down to its
effective lower bound, and x up to its effective upper bound. Moves of at
most the feasibility tolerance are skipped; if nothing moves there is no
lifted point.

**Why the lifted point is as good a root point.** The two columns are
identical, so every KKT row reads x and y only through a·(x + y), and the
objective only through c·(x + y). Moving t from y to x leaves every row
activity and the objective value unchanged, and t is clipped so that both
columns stay in their effective boxes. The lifted point therefore satisfies
every KKT row and the effective box with the root point's objective: it is
feasible and optimal for the KKT LP relaxation over the effective box
whenever the root point is. That is not the root LP itself. The root LP's
own column bounds (root propagation and probing, pins) can be tighter than
the effective box, and the rows the MIP adds at the root (the strong-duality
aggregation, cuts) are not KKT rows; either can cut the lifted point off,
as the rows cut off the alternate seed. The lifted point is only a seed:
every candidate a heuristic builds from it is a new point that goes through
the MIP's own acceptance.

**Why move toward the leader.** At a fixed leader the follower re-optimises
its own columns, so the value a follower twin carries in the root point is
not the leader's to keep. Held by the leader twin, the same value is a
leader decision the follower has to respond to. On satellites the follower
minimises the sum of the `s` columns that the leader maximises: with the
twins' value on the follower side the completion's follower sets y and with
it s to 0, and the point is worth -1 or -2 against the optimum -20 or -30.
Which twin carries the value is decided by the LP presolve of the cold root
LP: weak domination removes one of the two from the root LP, and since the
port of upstream HiGHS #3332 it removes the leader twin.

**Second seed, not a replacement.** The completion and the DVS runs from
the root LP point run first, unchanged. Only when they miss the root bound
do they run again from the lifted point:

- the completion: a second completion from the lifted point before the
  polish; the better of the two completions gets the one polish, the other
  is kept as it is. The second completion is uncapped like the first
  (bounded by the wall deadline and the effort left) and is charged to the
  chain budget on top of it;
- DVS (`bilevel_dvs_root_lp`, where the completion does not open the chain):
  the root-LP lane again from the lifted point, right after the lane from
  the root point and before the no-point run. The lifted lane costs about
  what the first lane costs (same short cap, warm from a point), while the
  no-point run starts cold with a cap of up to 30 s; when the lifted lane
  finds a point, the no-point run is skipped. The no-point run repeats from
  the lifted point only if it ran and left no point. The
  lifted lane's walk-out record, which decides whether the seeded DVS may
  continue from a lane point, replaces the root-point lane's record only
  when the lifted lane found a strictly better point;
- PADM: a second root PADM run from the lifted point, right after the run
  from the root point and before the alternate-seed pass, when that run
  missed the root bound and was seeded at the root point. With a
  completion in hand PADM is seeded at the completion on both runs, so the
  second run would repeat the first and does not happen. The lifted run
  starts from the root run's recorded warm state, as the alternate seed
  does, and leaves the record to the alternate seed. It shares the root
  run's allowance: when the root run started with no point in hand, the
  lifted run gets what the root run left of the no-point allowance
  (`padm_nopoint_cap` stays a total over the root, lifted and alternate
  runs) and does not start when nothing is left; otherwise it gets the pool
  left. With only the pool's leftovers after a root run that found a point
  short of the bound (satellites1-25_0_100: -18 against -20), the lifted run
  had 0.4 s and found nothing. Under the literature preset PADM is the only
  root heuristic, so this is the only lifted run there.

So a model without twins, and a root where the first attempt reaches the
root bound, run exactly as before. The table shows the lifted runs as
`Completion (lift)`, `DVS (lifted LP)`, `DVS (lift, no pt)` and
`PADM (lift)`; with `BEERS_ROOT_PRIMAL_LOG=1` (or `-V`) a `[leader-lift]`
line reports the twin classes and the number of moves. CLNS, the
alternate-seed pass and the seeded DVS keep their seeds.

**Where it fires.** A static census of the 434 curated instances (identical
columns in the original rows, same leader cost, follower cost 0) finds twins
on eight: the six satellites instances (200 to 820 follower twins each),
neos-787933_50_50 (41, all in one row) and supportcase12_0_100 (1). On every
other instance the lift is a no-op by construction.

**Measured** (2026-12-01, `-r lp-lp -j 1 -t 120`, seeds 0-4, the six
satellites instances; ports branch tip after the slow presolve port was
taken out, and an earlier tip with that port and the infinite-bound-range
port reverted). Completion or DVS reach
the root bound on 29 of 30 runs at the tip and 30 of 30 on the reverted
build, against 0 of 30 on both builds without the second seed. Solved at the
root (1 node): 29 of 30 and 30 of 30, against 8 of 30 and 12 of 30 without.
The one miss (satellites2-40_0_100, seed 2, tip) is a root point at which
the follower LP is infeasible; the completion fails from both points there.

| instance | tip without | tip with | reverted build without | reverted build with |
|---|---|---|---|---|
| satellites1-25_0_100 | 4/5 at the root (Polish 3x, PADM 1x), 1.8-5.9 s; seed 4 72 nodes, 30 s | 5/5, Completion (lift), 1.0-1.2 s | 5/5, Polish, 1.4-1.6 s | 5/5, Completion (lift), 0.6-0.7 s |
| satellites1-25_50_50 | 3/5 at the root, 4.4-5.1 s; 15 and 695 nodes on two seeds | 5/5, DVS (lifted LP), 1.2-1.4 s | 5/5, PADM, 3.5-8.4 s | 5/5, DVS (lifted LP), 1.4-1.8 s |
| satellites2-40_0_100 | 0/5, time limit | 4/5, Completion (lift), 8.2-13.5 s | 0/5, time limit | 5/5, Completion (lift), 4.8-10.3 s |
| satellites2-40_50_50 | 1/5, 44 s; 2 more in 33-35 nodes, 68-77 s | 5/5, DVS (lift, no pt), 5.7-7.9 s | 0/5 at the root; 1 solved in 24 nodes, 84 s | 5/5, DVS (lift, no pt) 4x, DVS (lifted LP) 1x, 6.4-10.7 s |
| satellites2-60-fs_0_100 | 0/5, time limit | 5/5, Completion (lift), 9.0-10.1 s | 1/5, PADM, 60 s | 5/5, Completion (lift), 5.7-8.2 s |
| satellites2-60-fs_50_50 | 0/5 at the root; 2 solved in 279-314 nodes, 74-88 s | 5/5, DVS (lifted LP), 3.3-5.3 s | 1/5, PADM, 50 s; 1 more in 211 nodes | 5/5, DVS (lifted LP) 4x, DVS (lift, no pt) 1x, 4.6-52 s |

The machine was shared (load 6-14), so the times are noisy; which engine
reaches the bound, the nodes and the LP iterations are not.

The price of trying the root point first is the first attempt's own cost:
the completion from the twins-at-0 leader takes 1.9-7.0 s on the
satellites2 `_0_100` instances of the reverted build (the lifted completion
then 0.04-0.19 s), and on satellites2-60-fs_50_50 the root-point DVS runs
took 15-47 s on three seeds before the lifted run closed the root in under
1 s.

**The lifted PADM run, measured** (2026-12-02, #247; `--preset
literature -r lp-lp -j 1 -t 300`, seeds 0-9, the six satellites instances,
on the ports branch with the pair-dual LP rule and the presolve range rule
of the same pull request). Solved at the root (1 node), with the lifted
PADM run, develop, and the ports branch before it:

| instance | with the lifted run | PADM (lift) injected | develop | ports branch without it |
|---|---|---|---|---|
| satellites1-25_0_100 | 9/10 | 5/10 | 7/10 | 4/10 |
| satellites1-25_50_50 | 10/10 | 10/10 | 10/10 | 0/10 |
| satellites2-60-fs_50_50 | 10/10 | 10/10 | 10/10 | 0/10 |
| satellites2-60-fs_0_100 | 1/10 | 1/10 | 0/10 | 0/10 |
| satellites2-40_0_100, satellites2-40_50_50 | 0/10 | 0 | 0/10 | 0/10 |

With the LP rule that also keeps the free sides of non-pair continuous
columns unboxed, and the lifted run sharing the root run's allowance
(same panel form): satellites1-25_0_100 10/10 at the root, all by
PADM (lift), 0.45x develop's time; satellites1-25_50_50 and
satellites2-60-fs_50_50 10/10 by PADM (lift), 1.35x and 1.45x develop's
time; satellites2-60-fs_0_100 0/10 (time limit, as develop).

The satellites2-40 instances and satellites2-60-fs_0_100 hit the time
limit under the literature preset in every arm (PADM finds nothing from
either point there). The root closes again where develop closes it, but
later: the lifted run comes after a full PADM run from the root point
(satellites1-25_50_50 2.4 s against develop's 1.5 s, satellites2-60-fs_50_50
34 s against 22 s, shifted geometric means). Under the default preset the
lifted PADM run happened on 2 of 60 satellites runs (Completion or DVS
reach the bound first), and on none of the 370 interKP, 120 clique and 170
generalized-interdiction runs of the same panels.

On 18 instances of other families (with Completion, Polish, PADM,
PADM (alt), DVS (root LP), DVS (seeded) or nothing as the root winner, and
the two other instances with twins; seed 0) status, objective, nodes and LP
iterations are identical with and without the second seed.
supportcase12_0_100 finds its one twin pair, but the lift moves nothing at
its root point; neos-787933_50_50 closes before the root heuristics run.

## Root-heuristic chain budget: soft, and checked BETWEEN engines (2026-09-15) (from kkt_heuristics.cpp, RootHeuristicPass)

The root heuristics run as one consecutive chain -- greedy's completion (one follower LP), the candidate polish, PADM -- under ONE soft budget (`BEERS_HEUR_POOL_FRAC`, 5% of the B&B limit, floored at 2 s). Who charges it (checked against the code 2026-12-15): the completions (`greedy-root`, `-alt`, `-lift`, the separation-round `greedy-sepa`) and the serial PADM runs (`padm-root`, `-alt`, `-lift` with the stall rescue), in effort under `BEERS_DETERMINISTIC` and in wall seconds otherwise. The polish, DVS, CLNS, the PADM lanes and the root lambda overlay charge nothing. The pool is sized and `heur_spent_` reset at the start of EVERY pass (the first-root-LP pass and, without a point, the end-of-root pass), so a solve can draw two pools; the alternate seed pass rewinds the counter and then charges both passes. The Heuristics table of the solving report (`-V`) checks the charging rows against the total charged ("Heuristics report"). Three properties, in order of importance:

**An engine is never truncated mid-run.** The budget is checked between engines only. Truncating is what made the old design waste work: a partial follower LP yields nothing at all, and the trace on the zero-upper-level-row models is literally `follower status 8` followed by `greedy-root --` and a solve that ends with no incumbent. The completions are therefore UNCAPPED -- bounded only by the wall deadline and the effort left -- and their cost still accrues to `heur_spent_` (since 2026-11-16 including the follower LP's presolve, which booked nothing before: square47_0_100's completion 0 -> 15.6 work-s; since the auxiliary-LP clock follow-up (also 2026-11-16) the build of its LPs, booked on the first run: 15.6 -> 18.3 work-s), it just cannot cut them off. This is what makes `eilA101-2_0_100`, `tbfp-network_0_100` and `supportcase6_0_100` produce a point from greedy's own completion, and what lets `neos-5104907-jarama_0_100` find 54500.8814088 where the shipped code found nothing at all.

**The stop rule is a CONJUNCTION: over budget AND holding a point.** The old check was `heur_pool_left() <= 0` with no point condition, which is the wrong half -- it quit the chain empty-handed exactly where the remaining engines were the only thing that could still produce a primal. With no point in hand the chain keeps going and padm-root is handed the whole remaining effort instead of the pool leftovers: a point is worth far more than the budget.

**...and the point has to be GOOD ENOUGH, not merely present** (`kHeuristicPointGap`, 0.50, `MipHeuristicHook.h`; `kHeurSkipGap` before 2026-12-15). Existence alone is the other wrong half. On `neos-933966_50_50` greedy's completion produced a point at a 99.93% relative gap, and on the strength of that the chain both latched its stop and denied PADM the "no point yet" cap override: `padm-alt` fell from 25.45 s finding 12320 to 3.37 s finding nothing, and the 99.93% point shipped. So a point counts only when `(best - root_dual_bound) / max(1, |best|) <= 0.50`, where `best` is the smallest objective in hand (tree incumbent and every found candidate; the KKT MIP is a minimisation). The denominator is absolute below 1 and relative above, matching the root-bound short-circuit in the same function, and it errs toward the old answer. Where the quality cannot be judged -- no finite root dual bound -- the old answer stands.

**Sizing is about the tree, not about the root.** `1.5 * root_work` ties the budget to how hard the root LP was, which is backwards -- the budget exists to protect the TREE. It also has two tails: 39% of a `-t 300` limit on jarama and 28% on cuanza at the top, its 2 s floor on most of the set at the bottom. A fraction of the limit has neither. The measured payoff is the one-node instances: on `neos-5104907-jarama_0_100` the chain stops after the completion, skipping a padm-root that closes zero alternations and (before it was deleted) a bound-move sweep that with a large pool spent 156.58 s re-deriving the completion's OWN objective; the tree gets ~155 s instead of 1.5 s and the solve lands at the stated limit instead of 15-60% over it.

## Root primal stack: DVS + complementarity RINS (2026-09-25, branch root-primal)

Goal: hold the primal OPTIMUM at the root (99 instances of the curated set
miss it in the baseline, primal-lab `miss99.txt`) and reduce the instances
without any primal point, without regressing runtime.  Knob table:
`solver_options.md`, "Root primal stack".  The work was done on the
pa-* / rev-* experiment branches; this is the kept subset, re-measured.

**Why PADM's point is stuck.** The root incumbent is mostly PADM's
(70 of the 99 misses) and it is 1-opt optimal over its own complementarity
pattern: 73-87% of single pair flips make the pinned LP infeasible.  64 of
the 99 optima are found in the tree by the lambda overlay at an integral
node LP with degenerate duals.  Two ways around the 1-opt wall:

* **Dual-vertex search (DVS, `beers/core/dual_vertex_search`).** The
  follower's dual polyhedron D does not depend on the leader.  Each vertex
  support S of D gives a pinned KKT LP V(S) whose optimum is bilevel
  feasible, so the optimum is min over vertices of V, and a simplex pivot
  on D is the coordinated two-pair move single flips cannot make.  Walk:
  start at the min-gap vertex of D at a point, neighbours = pivots of the
  nonbasic duals ranked by the entering side's primal residual, each
  evaluated as a warm pinned LP, first improvement in that order (best of
  the scan when none improves) with a tabu set, patience
  300, dry window, degenerate-plateau exit, stop at the root dual bound.
  From the ROOT LP point the min-gap vertex is the follower's dual optimum
  at the root leader; when its pinned LP is infeasible an elastic-gap
  feasibility phase walks D to a feasible pattern first.  DVS runs as the
  seeded last engine (`bilevel_dvs_seeded`), as an independent lane ahead of PADM on
  coupling-heavy models (`bilevel_dvs_root_lp`), and as the end-of-root no-point
  fallback (`bilevel_dvs_no_point`, with start presolve and dual-start IPM).
  The seeded walk is skipped above 10 000 presolved nonzeros
  (`RootPrimalConfig::dvs_max_nnz`, fixed): there it did 0 pivots and 1 LP in 97 of 97 calls
  over rpb-lean-434 / rpb-mid-434 (74.9 s, 91% of the seeded lane's cost).
* **Complementarity RINS (CLNS, `HighsPrimalHeuristics::complementarityLns`).**
  The optimum differs from the root incumbent in 1-15 pairs and from the
  root LP's satisfied sides in 0-9 (a since-removed CLNS diagnostic over miss99).  Pin
  every pair both points decide the same way on exactly one side (strict:
  a doubly-zero pair is degenerate and its pin is the usual wrong one),
  search the rest with `HighsSearch` in heuristic mode (pair branching,
  propagation, the lambda overlay), and retry an exhaustively searched
  neighbourhood with the least confident pins dropped (ladder).  The LP
  point is the root LP optimum before the root cuts (`firstlpsol`), at every
  restart root too: the complementarity intersection cuts cut off that
  vertex, and the re-solved point agrees with the incumbent on fewer pairs,
  so the neighbourhood grows and ends at the dry-node stop instead of being
  searched out (issue #324).  The search LP keeps the cuts.  Its
  publishes must not trigger the nested probe pass nor the node-cadence
  user-solution query (2AP05-5 fired the node heuristics 44 times from
  inside the root before this was suppressed).  On xuLarge most of its cost
  was the original-space repair LP of each publish (fresh Highs + presolve
  per publish); see "Persistent certification repair LP" below.

**Persistent certification repair LP**
(`transformNewIntegerFeasibleSolution`).  A publish that fails
`solutionFeasible` on the raw point (heuristic points meet rows only to
feastol, so nearly every heuristic publish) gets a repair LP: `orig_model_`
as a pure LP, one side of every complementarity pair pinned, integers fixed
to their rounded values.  Each `HighsMipSolverData` keeps ONE such `Highs`
object (`repair_lp_`), built on the first repair; each later repair sets
all column and row bounds (`changeColsBounds` / `changeRowsBounds` over the
full range, O(n) like the pin loops themselves) and re-solves warm from the
held basis.  Safe to keep for the object's lifetime: `orig_model_` is set
once in `init()` and restarts re-presolve `model_` only; sub-MIPs have
their own `HighsMipSolverData` and so their own LP over their own model;
the LP is destroyed with the MIP data.  Memory: it stays resident for the
whole solve -- a full copy of `orig_model_` plus the simplex (HEkk) data of
its last solve -- and each nested sub-MIP that repairs holds one more over
its own model while it runs; the fresh-LP path holds the same copy only
during a repair.  Options are the fresh LP's (output off, simplex, primal
feasibility tolerance = `mip_feasibility_tolerance`, capped at 1e-7 with
row pairs, presolve unless `mip_root_presolve_only`, the MIP's profiling);
`time_limit` is set per solve on the instance's cumulative run clock.

Cold solves are presolved on a freshly built LP: the first repair, and any
repair that finds the held LP without a basis (a presolved solve that ends
infeasible, interrupted or at the time limit clears it, `Highs.cpp`
`no_incumbent_lp_solution_or_basis`).  HiGHS skips presolve whenever the LP
holds a basis, so warm solves never presolve.  An unpresolved cold solve is
rejected: 0.14 vs 0.77 s on xuLarge1000-1, but at -t 300 (2026-09-30) it
fails supportcase12_0_100's repair after 101 863 iterations where the
presolved solve certifies in 64 491 (the warm-repair switch, removed
2026-09-28, failed the same way).  A warm solve is tick-clamped at 2x the last OPTIMAL
cold solve's ticks (floor 1e6): neos-4722843-widden_0_100's successive
incumbents are far apart and its warm repairs ran 40-84x the cold ticks
(3.1 s against 1.4 s cold), while every other warm repair over xu6 / real28
/ hitdvs stayed within 0.64x of its cold solve or under 1.1e5 ticks.  A
lost warm solve (clamped, or an outcome other than optimal / infeasible /
time limit) costs at most that clamp and is redone cold on a rebuilt LP,
which becomes the next warm start; when the caller's tick cap
(`repair_tick_cap_`, the root overlay) has no room left for the redo, the
warm result stands and goes through the same check as any repair result.
The caller's cap
covers both solves, and `repair_ticks_` charges both.  Deterministic: the
warm path and the fallback depend on ticks and the publish sequence only.
A warm solve can end on another optimal vertex, so the repaired objective
may differ in the last bits (2AP05-1: -37.999999999999993 vs -38), which
moves the tree (19 801 -> 19 853 nodes) but not the optimum.

Measured (-t 60, -j 1, 3 jobs, 2026-09-30, knob on vs the pre-change
binary; knob off is identical to it): identical status / primal / dual /
repair counts / heuristic objectives on xu6 + real28 + hitdvs + ident12 (195
instances) except the 2AP05-1/-15 node counts above; repair iterations
29 142 -> 15 840; xu6 wall 71.5 -> 64.1 s (xuLarge1000-1 16.7 -> 15.2 s:
warm repairs 0.025 s against 0.7-0.8 s cold), real28 223.1 -> 215.1 s,
hitdvs 321.5 -> 319.0 s.  Over those 195 no warm solve is lost; the only
repairs that find the LP without a basis are enigma-0.500000's (118 of 119,
infeasible repairs that presolve alone decides).  At -t 300 the warm solve
is lost on every repair of neos-4722843-widden_0_100 / _50_50 (4 of 5, 12
of 13): 0.47-0.51 s per repair against 0.32-0.36 s cold.  The remaining
cost is the cold first repair's presolve (0.75 s on xuLarge1000, invisible
to ticks); at a 0.4 ladder budget that first repair is CLNS's single
publish.  The saving grows with the CLNS budget: at the shipped
ladder budget of 1 effort s CLNS's `t_cert` over real28 is 10.4 -> 4.8 s and root_opt
4 -> 5 of 28 (xuLarge1000-8), at 2 s 12.9 -> 4.9 s (root_opt 6 = 6).

**CLNS ladder budget 0.4 -> 1.0 (2026-09-30; now fixed at 1.0, `RootPrimalConfig::clns_time`).**  On the
xuLarge root misses CLNS is budget-limited, not mechanism-limited: 0.4 effort
s buys ~10 sub-MIP nodes on those 1.3M-nonzero models and the optimum
appears at node 16-92 (0.4-2.8 effort s); at 8 effort s it hits all six
exactly.  Its cost was the cold repair LP per intermediate publish (~1.1 s
each, 4-6 publishes), which the persistent repair LP removes.  434 run
`repairwarm-clns1-300` (persistent repair LP + budget 1, -t 300, -j 1,
--jobs 3) vs `rpv2-defaults-300`: SOUND, 352 = 352 solved, root optimum
272 -> 277 of 299 (eil33-2_0_100, xuLarge1000-3, xuLarge1000-8,
xuLarge500-1, xuLarge600-7; 0 losses), common sgeo(1) 1.37 v 1.36,
sgeo(10) 2.43 v 2.42, median wall delta 0.000 s, 8 faster / 14 slower by
more than 5% of the 296 optimal-by-both instances with a parsed timing
line; over the solved-by-both instances +0.4%
sgeo at both shifts, concentrated on the 1-10 s bin (root-optimal xuLarge
searching bigger neighbourhoods), flat above 10 s.  CLNS own time 143 ->
189 s over the 434.  Budget 2 adds xuLarge1000-10 (5 of the 6 xuLarge
root misses) for about twice the cost and was not taken; xuLarge1000-1
(optimum at node 92) needs budget 8.  The arm also carries the
probe-knob-cull, heur-cleanup and parallel-cleanup merges, which have no
-j 1 434 run of their own.

**History of the stack** (Mac, -j 1, 2 jobs, pa-* branches; miss99
root_opt/root1, rest60 root_opt; base 1/30, 163):

| arm | miss99 | rest60 | own time rest60 |
|---|---|---|---|
| DVS seeded alone | 45 / 68 | 161 | 16.9 s |
| CLNS alone (2000 nodes, 0.5 s, ladder) | 50 / 65 | 161 | 23.0 s |
| DVS + CLNS | 64 / 79 | 160 | 37 s |
| + lane + fallback + no-point cap | 63-66 / 78-82 | 160 | -- |
| + bound stop, lane-seed skip, warm repair, seeded dry 0.15, early fallback (pa-final) | 65-68 / 79-82 | 160 | 51.8 s (lane 11.9, seeded 8.0, PADM 11.7, CLNS 20.2) |

rest60 "losses" are scorer artefacts: xuLarge1000-6, xuLarge900-5 and
interKP-500-100-3-1 get root points BETTER than the reference optimum (the
reference runs stopped inside the 0.01% gap), nursesched-sprint02 is 1091.5
at the root in the base too.  noprim24 (-t 300): no_primal 19 -> 16 from the
fallback (neos-934278_50_50, sing326_50_50, supportcase6_50_50) and the lane
(neos-631710_50_50).

**Determinism.**  The stack as first built stopped on WALL time (DVS caps
and LP time limits, CLNS budget and ladder deadline, PADM no-point charge),
so identical runs diverged under load.  Under `BEERS_DETERMINISTIC` all of it
is now budgeted by deterministic work: DVS by simplex ticks plus per-solve,
per-iteration-row, per-FTRAN, per-presolve and per-IPM-iteration charges
scaled by the model size (a warm pinned LP is ~10 iterations; its cost is
the per-solve overhead ticks do not see), every DVS LP tick-clamped by a
simplex interrupt callback; CLNS by search-LP and repair-LP ticks plus a
per-node and per-publish charge, with the search LP and its lambda-cleanup
LPs tick-clamped; the no-point cap by PADM's ticks.  The work models were
fitted to the per-call wall on the M2 (DVS: predicted/actual median 0.93,
p10 0.40, p90 1.34; CLNS: rms log error 0.75, 0.8 on xuLarge where its
budget binds), so the tuned caps keep their wall meaning on that machine.
DVS's tick weight is 0.23 since 2026-11-16 (0.26 before): the auxiliary-LP
clock added the scans to the LP effort it weighs, which its per-solve and
per-iteration terms had absorbed (determinism.md, "DVS tick weight"). PADM's
ticks include its block presolves and postsolves since 2026-11-16.
Evidence: the recommended stack on 14 instances run alone, with 3 parallel
jobs, and with 3 jobs plus 4 busy loops (wall up to 2x) gives identical
nodes, LP iterations, heuristic LP iterations, root incumbents and primal
bounds (14/14); the same binary with `BEERS_DETERMINISTIC=0` diverges on 5 of
14 between the idle and the 3-job run (air04's root incumbent and node
count among them).  Side effect of the clamp: CLNS on sing326_50_50 spent
86-90 s in ONE dive in wall mode (lambda-cleanup LPs of 700k-nonzero node
LPs), now 3 s.  Two traps met on the way: HiGHS keeps the callback input
across runs, so a clamp callback must assign `user_interrupt` both ways
(a flag left set stopped the next solve at iteration 0); and an
interrupted node LP must not enter HighsSearch's all-fixed recovery (fresh
LP with presolve, primal simplex, IPM), which it now skips for kInterrupt.

**Re-measured on branch root-primal** (M2, -j 1, 3 parallel jobs,
`runs/rpc-*`; same binary knobs off vs the recommended stack):

| | knobs off | recommended stack | pa-final (2 jobs, 1e-2 PADM step as here) |
|---|---|---|---|
| miss99 (-t 60) root_opt / root1 | 1 / 31 | **67 / 80** | 65-68 / 79-82 |
| rest60 (-t 120) root_opt | 163 | 160 (the same three better-than-reference points) | 160 |
| noprim24 (-t 300) no_primal | 20 | **16** (neos-934278, sing326, supportcase6, neos-631710) | 16 |
| rest60 wall sgeo (1 s shift) | 1.292 | 1.410 | 1.282 -> 1.308-1.580 |
| own time miss99: lane / seeded / fallback / PADM+alt / CLNS | -- | 24.5 / 9.5 / 10.8 / 20.3 / 21.5 s | 17.9 / 7.9 / 7.5 / 17.9 / 17.8 s |
| own time rest60: lane / seeded / PADM+alt / CLNS | -- | 12.3 / 9.4 / 13.0 / 19.1 = 53.8 s | 11.9 / 8.0 / 11.7 / 20.2 = 51.8 s |

Root-hit differences to pa-final's best run are xuLarge1000-3, eil33-2
(miss here) and xuLarge700-9 (hit here) -- the instances that already moved
between pa-final's own repeats.  Own time is higher mostly through load
(3 parallel jobs here vs 2; PADM, whose code is unchanged, is +11%) and
through the lane's cold starts: a clamp can only stop a simplex at an
iteration, so an uninterruptible cold factorization is not bounded by the
effort budget (ex9_50_50 lane: 1.2 effort s, 4.9 s wall).  A clamped
candidate LP ends the walk as "move-infeasible"/"gap-lp-fail" rather than
"time".

**Runtime budget pass (2026-09-26, branch root-primal-budget).**  On the
full curated set (the reference machine, 434, `-j 1`) the stack took root_opt 200 ->
265 and no_primal 21 -> 18 at 352 = 352 solved, but common-solved sgeo(1)
1.34 -> 1.50 (+12%), all of it on instances solved in 0.1-10 s.  On those
279 instances (primal-lab `easy.txt`) the regression is exactly the stack's
OWN time: wall minus own time is 0.984 x the baseline's.  So the pass cut
own time where it buys nothing, without touching what the hits need:

* *Early exit at the root bound* (every stack heuristic, the solver's own
  gap max(mip_rel_gap x |obj|, mip_abs_gap): DVS `stop_gap` / `stop_abs_gap`, CLNS the MIP prune test
  `lower_bound > optimality_limit`, before every rung and after every
  dive).  Correct and cheap, but it rarely fires (3 CLNS stops, 1 seeded
  skip, 6 lane bound stops on easy.txt): root gaps are wide.
* *Dry windows where the cost was* (sized offline from the per-call lines,
  which now carry `max_dry` / `max_dry_nodes`, then re-measured).  DVS
  checked its dry window only between iterations of up to 30 LPs, so a
  0.3 s window ran to 0.7 s on xuLarge; now per candidate.  The lane's
  window is relative, min(0.3, max(0.1, time of the last new best)): the
  general* lane wins improve last at ~0.01 s.  The seeded dry window
  (95% of improvements within 0.07 s) is 0.03 in the configs below: no
  root hit is lost down to 0.03 (offline and measured).  CLNS rungs stop
  after 100 nodes without an improving publish (2AP05 ran every rung to
  2000 nodes and published late or never): CLNS time on easy.txt 29.5 ->
  15.9 s, one root hit lost (2AP05-20).
* *Big-LP guards.*  No lane after a root LP of > 4 lane caps of effort
  (the lane's cold start costs about a root LP; ex9_50_50 spent 4.9 s in
  a 1 s lane); with no point the early fallback then runs at once
  (satellites2-40_50_50).  Behind every deterministic DVS call and CLNS
  ladder sits a last-resort wall clamp (max(1 s, 5 x the cap) + 0.05 s).  It was
  tried at 2 and 3 first: the work model is ~3x low on some xuLarge CLNS
  rungs, and under 3 parallel jobs the clamp then cut xuLarge700-9's
  publishing rung in one repeat and not in the next -- a safety net that
  fires in normal operation makes the root hits load-dependent.  (With the
  root-LP skip and the overlay off, ex9_50_50's lane stops at 2.2 s wall
  at factor 2 and at 3.4 s at 5, for 1 s of cap; the skip makes it moot.)
* *The tree's node-0 overlay at the root* (`bilevel_root_dual_overlay`).  ex9 /
  ex10_50_50's optimum is the root LP bound and the tree finds it at its
  first node through the lambda overlay; the stack spent 30-60 s in the
  fallback first.  Running the same overlay on the first root LP point
  closes both at the root (ex9 34 -> 14.6 s, knobs off 18.9 s; ex10 time
  limit -> 55.7 s at -t 60), and at the end of root it preempts the
  fallback.  The overlay point satisfies rows only to feastol, so it goes
  through addIncumbent and its repair LP, and both LPs are tick-clamped
  relative to the root LP (0.02 / 0.1 x its ticks; the unclamped cleanup
  LP ran 11 s on sing326/sing44_0_100, the warm-repair switch's unpresolved
  first repair 7 s on neos-2746589-doon_0_100; the cap covers the warm
  solve and any cold redo of the persistent repair LP; at 0.1 the clamped
  cleanups of noprim24's huge models still summed to 95 s for nothing).  At the first root LP it only runs after a root LP
  of >= 4 effort seconds (2026-11-24; 20 before).  The gate was 20
  because below it the portfolio found such points cheaply and the
  overlay was cost (5.1 s own time on easy.txt, 10.1 s on rest60, e.g.
  +2 s on bab2_0_100 for a root the completion closes).  4 effort s is
  the root LP above which the root pass, where its root-LP DVS lane can
  run, skips that lane and, with no point in hand, runs the no-point
  fallback early (the overlay runs before the pass, so its point
  suppresses the fallback; 4 x the
  lane's default 1 s cap; the two numbers are separate and agree at the
  default); where the completion runs the pass does not change at 4.
  434 campaigns of 2026-11-24 (300 s, one thread): no solved tree changes
  (`-r lp-lp` 351 of 351, `-r mip-lp` 220 of 220 identical in nodes and
  LP iterations).  Under `-r lp-lp` the root heuristic time moves both
  ways: +1 to +2 s on bab2, sing326, sing44_0_100 and neos-934278_0_100,
  -6 to -10 s on neos-957323_0_100 and neos-631710, -40 s summed over
  the set.  The lower gate is for root LPs that are answered faster: a
  root that drops from above 20 to between 4 and 20 effort s lost the
  overlay and paid the fallback or the completion instead.

Measured on the M2 (`-j 1`, 3 parallel jobs, nothing else running;
primal-lab `runs/bud-*`, scored with `bud_score.py` / `bud_pair.py`).
"orig" is the stack as it was (seeded DVS dry window 0.15, no overlay, the
new defaults switched off: no DVS candidate dry window, no relative lane dry
window, no CLNS dry node count, no heuristic wall factor, no root-LP DVS
lane).  The other arms share the root dual overlay and a seeded dry window
of 0.03; LEAN (the recommended configuration) runs a CLNS ladder budget of
0.3 with the default lane dry floor 0.05, MID a CLNS budget of 0.4 and a
root-LP dry-window floor of 0.1, FULL a CLNS budget of 0.5 and the same
floor.  These parameters are fixed in `beers/mip/root_primal.hpp` now
(seeded dry window 0.03, root-LP dry floor 0.1, CLNS budget 1.0,
`kHeurWallFactor` 5).  Wall ratios are
common-solved sgeo(1) against a knobs-off run of the same binary,
interleaved, two repeats; knobs-off repeats agree to 0.985-1.012, so read
+-1%.  Nodes, LP iterations and root hits are identical between repeats.

| | orig | FULL | MID | **LEAN** |
|---|---|---|---|---|
| miss99 (-t 60) root_opt / root1 (knobs off 1 / 31) | 67 / 81 | 68 / 80 | 68 / 80 | 62 / 75 |
| easy.txt (-t 60) root_opt (knobs off 150) | 212 | 211 | 211 | 206 |
| rest60 (-t 120) root_opt (knobs off 163) | 160 | 160 | 160 | 160 |
| noprim24 (-t 300) no_primal (knobs off 20) | 16 | 16 | 16 | **16** |
| own time noprim24: lane / fallback / overlay | 58.9 / 369.9 / -- s | 4.1 / 204.0 / 94.6 s (clamp 0.1) | 5.0 / 313.6 / 27.8 s | 5.1 / 313.1 / 29.2 s |
| easy.txt wall vs knobs off | 1.073 | 1.023 / 1.025 | 1.020-1.033 | **1.019 / 1.020** |
| rest60 wall vs knobs off | 1.037 | 1.007 / 1.009 | 1.006 / 1.008 | **1.007 / 1.004** |
| own time easy.txt (CLNS / lane / seeded) | 29.5 / 22.1 / 13.2 = 64.8 s | 15.9 / 12.1 / 5.6 = 33.6 s | 14.0 / 12.3 / 5.7 = 32.1 s | **11.9 / 9.4 / 5.6 = 26.9 s** |
| own time rest60 (+ fallback, overlay) | 18.3 / 11.2 / 8.3 = 37.8 s | 8.5 / 6.2 / 3.9 + 0.5 = 19.0 s | 7.6 / 6.1 / 3.7 + 0.2 = 17.6 s | **6.6 / 5.2 / 3.7 + 0.2 = 15.7 s** |
| own time miss99 (+ fallback, overlay) | 20.2 / 22.3 / 9.3 + 7.7 = 59.5 s | 14.2 / 10.7 / 3.6 + 0.3 = 28.8 s | 12.2 / 11.1 / 3.7 + 0.8 = 27.8 s | **10.2 / 8.9 / 3.6 + 0.6 = 23.2 s** |

(FULL: branch state 72c238fe69 -- wall factor 2, per-call CLNS clamp --
for easy/rest, b924c36876 for miss99; MID: b924c36876; LEAN:
a8205cad92.  The later commits change nothing on these lists but the
clamp's load-dependent cuts.  The MID miss99 run lost ex10_50_50 to the
-t 60 limit -- its root LP alone takes 54-58 s -- so its 67 / 79 there is
68 / 80 with ex10 counted as in FULL.)

The own time falls by 49-59% against orig; the wall regression on the
easy instances from +7.3% to +2%.  On easy.txt LP iterations (heuristic
LPs included) are geo x1.08 against knobs off while nodes fall 5% (geo
0.951-0.956).  LEAN's six lost root hits are five xuLarge CLNS wins
(they need 0.3-0.5 effort s of CLNS) and general30-20-10-20-20-10 (lane
dry floor 0.05; its lane improves after a 0.06 s gap): MID keeps them for
+5 s own time on easy.txt (+~0.5% wall).  What is left of LEAN's cost on
easy.txt is mostly those families' hits' price: xuLarge (CLNS + lane
~11 s over 17 instances) and the general* lanes (45 instances, ~0.05 s
each, 17 root wins) -- the 0.1-1 s bin carries the whole remaining
regression (x1.028; the 1-10 s bin is x1.004).

**Dead ends (measured, not included):**
* Complementarity dive (with dive ordering, feasibility lane,
  lambda-overlay dive, continue): 43/57 at best, +10 s own time over rest60;
  0 points on the no-primal set.
* PADM post pass with path relinking: 32/49, subsumed by
  DVS + CLNS.  PADM basin-escape retry: better root point
  on 28/89 but 2-3 s on xuLarge; the 1e-4 PADM cut step does not fix the
  sub-1% misses (the partial-minimum stall binds first).  1-flip pattern
  search: finds nothing (PADM is 1-opt).
* DVS: pinned LP over the primal block only (1.8x cheaper
  LPs, other trajectories, 62-63/77-78), objective cutoff on candidate LPs
  (66/80), keeping a dual that leaves at a nonzero bound
  (hit-neutral, +6 s), dual-simplex option variants (no
  change in ms/LP), the lane on every model (+2 root optima for +15 s lane
  time), the lane point as PADM's cut (lost xuLarge600-7).
* CLNS: RENS lane (pin root-LP-satisfied sides; 40/55 vs 38/55 for +5 s),
  re-centred iterated RINS without the ladder (21 vs 20), no-good reuse,
  pseudocost merge and conflict statistics across calls (pa-clnsreuse):
  dead knobs, dropped.

**Review pass (2026-09-26, branch rev2-design).**  One umbrella
switch replaced the 13-knob configuration (values: the MID
arm above; `beers/mip/root_primal.hpp`), settled A/B knobs became
constants, and CLNS / the root overlay moved into `beers/mip/RootPrimal.cpp`
(knob table: `solver_options.md`).  Measured changes (M2, `-j 1`, 2 jobs,
MID config, primal-lab `runs/rv-*`):

**Default flip (2026-09-28).**  The umbrella is gone and the stack ships
ON: every knob in `root_primal.hpp` now carries the MID value as its own
default and acts purely as a DISABLE switch (`bilevel_clns=off`, `bilevel_dvs_seeded=off`,
...).  Certified by `rpv2-300` on the 434-instance curated set -- 352 = 352
solved, identical 299 opt / 53 infeas / 82 TL, 0 objective disagreements,
0 primal-beats-dual, wall on the 352 common 1549.2 -> 1529.4 s (-1.28%),
and the node-0 incumbent equal to the best known on 294 of 359 scored
against 219 (61.0% -> 81.9%).  Dropping the umbrella also ends its name
collision with `HighsLpRelaxation`'s cold-root primal-simplex gate, which
then read the same variable: switching the umbrella off used to disable
that too.

| change | miss99 root_opt/root1 | easy root_opt/root1 | rest60 root_opt | stack effort miss / easy / rest |
|---|---|---|---|---|
| before (best-improvement DVS) | 67 / 79 | 211 / 221 | 160 | 26.5 / 31.3 / 19.4 s |
| **DVS first improvement** (kept) | **68 / 80** | **212 / 222** | 160 | **22.2 / 28.0 / 18.7 s** (lane 11.2 -> 6.8 / 13.8 -> 10.4 / 6.8 -> 6.1) |
| + seeded dry clock started after the start LPs (dead) | 68 / 80 (DVS hits unchanged) | -- | -- | seeded +0.3 s on miss99 |

First improvement: the scan is ranked by the entering side's residual, so
the first improving neighbour is usually a good one; best improvement spent
~30 pinned LPs per move and a capped xuLarge lane made 3-6 moves.  The
dry-clock variant (4-8 seeded calls per set end "dry" at iters=0 because
their start LPs outlast the 0.03 s window, 0.25 s each for nothing) buys
nothing when those calls do walk.
