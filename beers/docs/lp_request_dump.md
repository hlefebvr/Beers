# LP request dumps and their replay

`BEERS_LP_DUMP` writes selected LP solve requests to self-contained files;
`beers-lp-replay` (built from `beers/check/BeersLpReplay.cpp`) solves them
again with the native solver and with Beers LP. Together they let one LP the
solver met be studied outside the solver: the cold root LP after MIP presolve
and complementarity presolve, a pair-tree node LP, a lambda-cleanup LP, a
face LP.

Code: `beers/lp_iface/LpRequestDump.{h,cpp}` (hook and format),
`beers/lp_iface/BeersObjectLp.cpp` (the call site), the root marker in
`HighsLpRelaxation::run`, the replay driver in `beers/check`. Test:
`beers_lp_request_dump_replay` (`beers/check/check_lp_replay.py`).

## 1. The diagnostic

```
BEERS_LP_DUMP=<directory>,<class>:<occurrences>[,<class>:<occurrences>...][,stop:before|stop:after]
```

- `<directory>` must exist. Each selected request becomes
  `<directory>/<class>-<occurrence>.blpd` (`any-<serial>.blpd` for the `any`
  counter). An existing file of that name is overwritten.
- `<class>` is one of

  | class | requests |
  |---|---|
  | `root` | the first solve of a MIP's main LP relaxation (`lps[0]`) outside sub-MIPs and side threads: the LP `evaluateRootLp` hands to the LP solver after MIP presolve and complementarity presolve, once per root (re)start. `root:1` is the main solve's cold root LP. |
  | `tree` | pair-tree node LPs and their separation re-solves (hint `kLpHintBilevelPairTree`) |
  | `probe` | complementarity probe re-solves (`kLpHintComplProbe`) |
  | `cleanup` | lambda-cleanup LPs (`kLpHintBilevelCleanup` without `kLpHintFaceLp`) |
  | `face` | face LPs of the face-canonical branching point (`kLpHintFaceLp`) |
  | `other` | every other request (auxiliary LPs, solves without a route hint, ...) |
  | `any` | every request, counted by the process-wide request serial |

  The hints decide the class, except `root`, which the caller marks with an
  `LpRequestDumpScope` (no hint names it). Classes are the same with
  either simplex solver (`bilevel_simplex_solver`) and under
  `--preset literature`.
- `<occurrences>` counts the requests of that class from 1 in the order the
  process issues them: `N` (the N-th), `N-M` (N to M), `%K` (every K-th),
  `all`.
- `stop:before` ends the process (exit status 0, message on stderr) once
  every selection has been written, before the last selected solve runs;
  `stop:after` once its outcome is written. Both need finite selections
  (`N` or `N-M`) and are meant for `-j 1`.

Examples: `BEERS_LP_DUMP=/tmp/d,root:1,stop:before` (the cold root LP, no
solve); `BEERS_LP_DUMP=/tmp/d,tree:1000-1010,cleanup:%500`.

The value is parsed strictly: an empty value, a missing directory, an unknown
class, a malformed or zero count, `N-M` with `M < N`, or `stop` with an
infinite selection is a usage error. The solver binary checks it at startup
(exit status 1, before the banner); any other process stops at its first LP
solve with the same message and exit status 1.

Each dump prints one stderr line `BEERS_LP_DUMP: wrote <path> class=
occurrence= serial= cols= rows= nnz= basis=`.

### Where the hook sits, and its cost

`BeersObjectLp::solve()` is the one entry every LP's solve passes through
(every LP of the MIP and bilevel layers is a solver object solved through
it, [simplex_interface.md](simplex_interface.md#lps-on-their-solver-objects)):
an LP with the engine's routes is one too (the routes sit behind its
solver object and see every request, routed or not, inside the object's
`resolve`), so a request is dumped once. (Until 2026-11-25 a composite LP
backend held the routes and only the outermost LP dumped; until
2026-11-26 the LPs other than the relaxation went through the LP
interface's HiGHS adapter, whose `solve()` called the hook.) The hook
(`lpRequestDumpBefore` / `lpRequestDumpAfter` taking the `BeersObjectLp`)
reads the solver object (model, basis, options), the object LP's entry
and its clock. It reads the basis without changing what the object or its
simplex solver keep (a basis the simplex solver holds back in its own
form, status by status otherwise, nothing exported and no state remembered
as handed out), so a dumping run solves as a plain one; the object's own
basis is dumped without its tag. Before the solve the hook writes the
request part; after it, it appends the outcome.

**Since 2026-11-26** this holds for every LP, not only the relaxation.
Until then the dump of an LP behind the adapter read its basis through the
adapter's `getBasis`, which read the basis tag and with it could mark a
retained state as handed out, so turning the dump on could change a later
basis install of that LP; and its basis block was the adapter's view. Now
every dump is written by the same entry: the basis block holds the
statuses as the object or its simplex solver holds them, without a payload
or tag (the block never stored one), and a dump-on run solves exactly as a
dump-off run. The file format (version 1) is unchanged: `beers-lp-replay`
reads dumps written before and after the change alike. Only the free-text
provenance string names its field `source=` (was `backend=`), and the
replay's `LPREPLAY_DUMP` line prints `source=` likewise.

Unset, the hook costs one load and branch per solve (a function-local
static); the root marker costs the same per `run()`. Nothing else changes:
the dump reads the LP through const queries only (the native options
through the solver object's `getOptions()`, a const view). The test checks that a dumping run and a plain run agree on
status, bounds, nodes, LP iterations and synthetic ticks.

What the hook does not see: solves that do not go through an object LP
(the PADM blocks with integer columns or a quadratic objective and the KKT
model on their own `Highs` objects, plain solver objects of the
heuristics).

## 2. What a dump holds

- **Request**: class, occurrence, process-wide request serial, backend kind,
  start (warm / cold), requested and resolved method, presolve and crossover
  toggles, time / work / iteration / barrier-iteration limits, the work
  deadline and the backend's `effort()` at the request (the deadline is
  absolute on that clock), the objective cutoff, whether an interrupt flag
  was set, the hint bits, the backend's solve defaults (feasibility
  tolerances, iteration and time limit, drop threshold) and capability bits.
  The interface has no "ray wanted" field: whether a caller reads a Farkas
  ray or duals is decided after the solve; the class and hints are the
  record of it.
- **Model** exactly as the backend holds it (its data views, else the
  per-column queries): dimensions, sense, offset, costs, column and row
  bounds, the column-wise matrix.
- **Basis**: the statuses `getBasis()` reports at the request, when the
  backend has a valid basis (with `start == cold` the solve ignores it). A
  backend payload (edge weights, engine tags) is not dumped. For an LP
  with the engine's routes this is the object's view: while the node route's engine holds
  the LP it is the engine's basis, after a cleanup-lane or face-lane answer it
  is that lane's, otherwise the native one. A warm node-route solve
  continues from the engine's own live state, which can differ.
- **Native options**: every option of the LP's solver object that
  differs from its default, typed, and its solve entry point (full run or the
  minimal LP solve).
- **Outcome** (after the solve): status, call status, native status code,
  objective, primal and dual solution status, basis validity, maximum
  infeasibilities, simplex / barrier / crossover iterations, work, seconds,
  route, and engine flags (the LP has the engine's routes; node route answered, from a cold
  engine start, workspace built in this solve; cleanup lane answered, from a
  cold start, lane engine without an earlier solve).

## 3. File format (version 1)

Little-endian, IEEE doubles stored as their 8 bytes (no decimal round trip:
a reload is bit-exact). Enumerations are stored as the numeric values of
their `LpSolverTypes.h` declarations (`LpStatus`, `LpMethod`, `LpToggle`,
`LpStart`, `BeersLpSource`, `LpBasisStatus`, `LpSolutionStatus`,
`LpReturn`, `LpSolveRoute`) at format version 1; a renumbering of those
enumerations needs a new version.

```
"BEERSLPD"   8 bytes magic
u32 version  (1)
u32 flags    (0)
blocks: u8 tag, u64 payload length, payload
```

Readers skip blocks with unknown tags, so a later version can add blocks.
Strings are `u32 length + bytes`.

| tag | block | payload |
|---|---|---|
| 1 | request | str class, i64 occurrence, i64 serial, u8 backend, u8 start, u8 method, u8 resolved method, u8 presolve, u8 crossover, f64 time limit, f64 work limit, f64 work deadline, i64 iteration limit, i64 barrier iteration limit, f64 cutoff, u8 interrupt set, u32 hints, f64 effort at the request, f64 primal tolerance, f64 dual tolerance, i64 default iteration limit, f64 default time limit, f64 drop threshold, u32 capabilities, str provenance |
| 2 | model | i64 columns n, i64 rows m, u8 sense (0 min, 1 max), f64 offset, f64[n] costs, f64[n] lower, f64[n] upper, f64[m] row lower, f64[m] row upper, i64 nnz, i32[n+1] column starts, i32[nnz] row indices, f64[nnz] values |
| 3 | basis | u8 valid, u8 exact, i64 n, i64 m, u8[n] column statuses, u8[m] row statuses (0 lower, 1 basic, 2 upper, 3 zero, 4 nonbasic) |
| 4 | native options | u8 entry (0 full run, 1 minimal LP solve), u32 count, per option: str name, u8 type (0 bool, 1 int, 2 double, 3 string), value (i64, i64, f64, str) |
| 5 | outcome | u8 status, u8 call status, i32 native status, f64 objective, u8 primal status, u8 dual status, u8 basis valid, f64 max primal infeasibility, f64 max dual infeasibility, i64 simplex, i64 barrier, i64 crossover iterations, f64 work, f64 seconds, u8 route, u32 engine flags |
| 255 | end | empty |

Infinite bounds and limits are stored as the IEEE infinities the interface
uses (`kLpInf`); "no iteration limit" is `INT64_MAX` (`kLpCountInf`).

The hook writes blocks 1-4 before the solve and appends 5 and 255 after it. A
dump without them (the process stopped, `stop:before`, or a crash in the
solve) still reads: `outcome=no complete=0` in the replay's dump line.

The predecessor format, the node-LP workload stream (`.pinwl`,
`beers/check/lp_workload.h`, with its `.pinopt` options sidecar), records a
whole trace of one LP (model blocks, then per solve bound edits and bases)
and needs the trace to be meaningful; a request dump is one request, carries
its own options and outcome, and needs nothing else.

## 4. Replay: `beers-lp-replay`

```
beers-lp-replay DUMP... [--arms native,native-presolve,beers-lp,presolve-beers-lp]
                [--time-limit S] [--agree] [--tolerance T]
                [--beers-config auto|cold|node|lane] [--beers-perturb on|off]
                [--request-limits on|off] [--method dual|dumped]
                [--start dumped|slack] [--cold-entry route|on|off] [--sequence]
                [--roundtrip] [--expect-captured]
```

One solve per arm and dump, on the calling thread. Arms:

| arm | what runs |
|---|---|
| `native` | a fresh LP on its own solver object (no route class, full-run entry) with the dumped native options (output, threads, time limit, presolve, solver, cutoff and iteration-limit options excepted: the arm sets those), the dumped feasibility tolerances, LP presolve off, dual simplex, warm from the dumped basis when there is one and the request was warm, else from slack. |
| `native-presolve` | the same with LP presolve on, always cold (presolve ignores a basis). Its iteration count includes the postsolve clean-up. |
| `beers-lp` | a fresh `beers::lp::DualSimplex`, configured (below), loaded with the dumped model, `solveFromBasis` from the dumped basis or from slack, with the bounds as a full diff (what the node route's pending engine passes). |
| `presolve-beers-lp` | a native `Highs` with the dumped options: `presolve()`; Beers LP (cold configuration) from slack on the reduced LP; `postsolve()` with the engine's primal and dual values and basis, which runs the native clean-up simplex from the postsolved basis. `engine_iterations` are the engine's, `cleanup_iterations` the native clean-up's: what Beers LP would have to take over to do without the native solver. If presolve decides the LP, or the reduced LP has no rows or columns, the arm reports that and runs no engine. If the engine does not end Optimal the arm stops before postsolve and reports the engine's ending. |

Beers LP configurations (`--beers-config`, default `auto`: `node` for tree
and probe dumps, `lane` for cleanup and face dumps, `cold` otherwise):

- `cold`: what a cold solve with no fallback behind it should use: a
  standalone engine (`Config::standalone`, see
  [beers_lp_design.md, sections 6 to 8](beers_lp_design.md#6-the-dual-simplex-iteration)):
  certified infeasibility (an Infeasible answer is proven with the
  tolerance-relaxed Farkas test), the standalone recoveries and the
  standalone entry perturbation (`--beers-perturb off` leaves the solve
  unperturbed); the engine's exact DSE update and the native tolerances
  rather than the lane's approximate update and 1e-9 primal tolerance, which
  the lane chose for the cleanup LPs' conditioning and per-call cost.
- `node`: the node route's workspace (pair-tree hint: the artificial box as
  the phase-1 side; probe LPs of models without pairs: no entry
  perturbation; root hint: the entry perturbation also on the cold entry,
  `Request::perturbColdEntry`), the engine defaults otherwise.
- `lane`: the cleanup lane's engine, with the exact weight update of its
  cold solves and, for a primal request from a basis, its cold primal start
  (primal phase 2 from that basis).

Limits: `--time-limit` (default 600 s) bounds each solve; with
`--request-limits on` (default) the dumped cutoff and iteration limit apply
too (the backend default when the request set none). `--method dumped` runs
the dumped method on the native arms instead of dual simplex (a zero-cost
root LP is solved with primal simplex in the solver). `--start slack`
ignores the dumped basis. `--cold-entry` sets the entry perturbation of the
Beers LP arm's cold entry from a basis: `route` (default) as the node
configuration's rule above (root requests), `on` always, `off` never; the
node route itself also perturbs its slack starts and its first start after
a decline, which a single dump does not tell apart.

Output, one line per solve:

```
LPREPLAY dump= class= occurrence= arm= status= objective= iterations=
         cleanup_iterations= engine_iterations= work= refactors= decline=
         recovery= refused= start= wall= load_s= presolve_s= reduced_rows= reduced_cols=
         rows= cols= nnz= [k_refactor= k_chuzr= k_btran= k_price= k_ratio=
         k_ftran= k_tau= k_verify= k_eta= k_weightseed= k_primal=]
```

- `status`: the interface status names for the native arms (`Optimal`,
  `Infeasible`, `Cutoff`, `IterationLimit`, `TimeLimit`, ...); the engine's
  for `beers-lp` (`Optimal`, `Cutoff`, `Infeasible`, `IterationLimit`,
  `TimeLimit`, `Unbounded`, `Unreliable` with `decline=<reason>`), and
  `Refused` with `refused=<gate>` when the engine does not take the LP
  (`maximise`, `empty`, `load:<why>`).
- `recovery`: `<step>:<reason>` when a restart of the engine's recovery
  chain answered after the solve's first attempt declined with `<reason>`
  (`fresh_basis`, `entry_basis`, `standalone`; the `node` configuration only), else `-`.
- `work`: native effort units (synthetic ticks) for the native arms, the
  engine's iteration work units (`BasisFactor::iterationWork`) for the
  engine; the two are different clocks.
- `refactors`: engine refactorizations; -1 where the native solver does not
  report them.
- `wall`: the solve, including the engine's load (`load_s` alone); for
  `presolve-beers-lp` presolve, engine and postsolve (`presolve_s` alone).
- `k_*`: shares of the engine solve's cycles per kernel, with
  `BEERS_LP_TIMERS=1` (x86-64; the counters cost a few percent of the
  engine's wall).
- `a_*` (engine arms): the solve's iteration anatomy from the engine's
  counters: dual and primal iterations (`a_dual`, `a_primal`, of which
  primal phase 1 `a_p1prim`; dual phase-1 iterations `a_p1dual` and runs
  `a_p1runs`), zero dual / primal steps (`a_ddegen`, `a_pdegen`), bound
  flips, cost shifts by source (all `a_shifts`; install, ratio test,
  entry-perturbation repair, phase-1 leftovers, passed candidates), entry and tie-ladder perturbation, stalls, rejected rows,
  recovery iterations, refactors by reason (`a_ref_*`).

Per dump also `LPREPLAY_DUMP` (what the file holds, with the captured
outcome and seconds, and `presolve`: the LP presolve the request runs with,
from its toggle or the solver object's default; -1 when neither tells), with several arms or `--agree` `LPREPLAY_AGREE` (definitive
statuses Optimal / Infeasible / Unbounded must be equal, Optimal objectives
within `--tolerance`, default 1e-6 relative; `--agree` makes a disagreement
exit status 2), when the `native` and the `beers-lp` arm both end Optimal
`LPREPLAY_VERTEX` (`same_basis`, `max_dx` the largest column difference
relative to max(1, |x|), `mass_native` / `mass_beers` the multiplier mass:
the sum of the values of the zero-cost columns, on a KKT model its dual
block, and `positive_native` / `positive_beers` how many of them exceed
1e-9), with `--roundtrip` `LPREPLAY_ROUNDTRIP` (the file reloads and
rewrites byte for byte, and the native backend loaded with the model returns
it bit for bit) and with `--expect-captured` `LPREPLAY_CAPTURED`.

### What a replay reproduces

`--expect-captured` compares the `beers-lp` arm with the in-solver outcome
(status, objective, iterations) where the in-solver engine started from the
dumped basis on a fresh engine, the one case a single request determines:
the node route's cold engine start on a workspace built in that solve (the
first pair-tree solve) and the cleanup lane's cold start on an engine
without an earlier solve. Both reproduce bit for bit in the test. A warm
node-route solve continues from engine state that is not part of a request
(DSE weights, shifts, the adaptive phase-1 statistics, the factor), often a
kept state of another node; `--sequence` replays a run's dumps of one LP in
order and continues the previous replayed state wherever the in-solver
answer was a warm engine solve, which reproduces the continuations but not
the restores (measured on three check instances, 2026-11-20: 150 of 367,
19 of 28 and 224 of 680 warm tree solves exact). Other dumps report
`comparable=0` with the reason.

### Exit status

0; 1 usage or an unreadable dump; 2 a requested check failed (`--agree`,
`--roundtrip`, `--expect-captured` with a mismatch or with nothing
comparable).
