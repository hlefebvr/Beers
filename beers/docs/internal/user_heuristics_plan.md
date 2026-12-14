# User-defined bilevel heuristics — design record (issue #3)

Status: **implemented** (branch `feat/user-heuristics`). This file was the implementation plan;
sections 1-4 are kept as agreed, and section 5 records how the implementation realised them,
where it had to decide something the plan left open, and how it was verified. The user-facing
guide is [`heuristics.md`, "User-defined heuristics"](../heuristics.md#user-defined-heuristics-issue-3-2026-10);
the interface is `core/bilevel_heuristic.h`; the example is
[`examples/bilevel_user_heuristic.cpp`](../../examples/bilevel_user_heuristic.cpp).

## 1. Where we are

One `MipHeuristicHook` (`KktReformulation::HeurHookAdapter`) → `KktHeuristics::run_heuristics`,
a hard-wired switch over four call points:

| Call point | Built-in flow today | Budget |
|---|---|---|
| `kFirstRootLp` | `RootHeuristicPass::run()`: greedy → *check* → DVS-rootlp → PADM → *check* → alt-seed pass → *check* → join PADM lanes → DVS-seeded → `inject_best` | ONE soft pool (`BEERS_HEUR_POOL_FRAC`=5 % of `-t`), checked **between** engines; latch = over pool **and** good point in hand, or wall deadline; `stopped_at_bound_` short-circuit. Once per solve. |
| `kRootSepaRound` | greedy only, while no incumbent | same pool, face dedup |
| `kRootDone` | second pass iff seed moved and no incumbent; DVS-nopoint | same pool |
| `kNode` | warm-up 5 s → `padm_run_node` via `node_heur_scaffold` | per-engine wall pool (5 %), shared node pool (2 %), exponential backoff on dry runs, global dry-streak kill switch |

Certification is already sound: `trySolution` → `certifyUserSolution` checks bounds, rows,
integrality **and complementarity** on the full KKT vector, with dual re-derivation at fixed
primal (`repairAtFixedPrimal`). A point that is linearly feasible but not follower-optimal has no
KKT completion → rejected. User heuristics must go through this path and nothing else.

## 2. Design

### 2.1 Public interface (`beers/core/bilevel_heuristic.h`, new)

```cpp
namespace beers {

enum class HeuristicCallPoint : unsigned { kRoot = 1, kRootSepaRound = 2, kRootDone = 4, kNode = 8 };

enum class RootSlot { kFirst, kLast };      // relative to the built-in root pass

struct HeuristicSchedule {
  unsigned call_points = unsigned(HeuristicCallPoint::kRoot);   // bitmask
  RootSlot root_slot   = RootSlot::kLast;
  double   time_cap    = 0;     // wall seconds per call; 0 => 5 % of -t (see 2.3)
  char     source_letter = 'U'; // tree-table "Src" letter (implemented default: 'E', see 5)
  int      node_freq   = 1;     // fire on every k-th kNode dispatch
  int      node_min_depth = 0;
  bool     backoff     = true;  // exponential backoff after dry node runs
};

class BilevelHeuristicContext;     // read-only view, valid for ONE call (2.2)
class BilevelCandidateSink;        // submission channel, valid for ONE call (2.4)

class BilevelHeuristic {
 public:
  virtual ~BilevelHeuristic() = default;
  virtual std::string name() const = 0;               // table row, attribution
  virtual HeuristicSchedule schedule() const { return {}; }
  virtual void on_solve_start(const BilevelHeuristicContext&) {}  // reset hook
  virtual void run(const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) = 0;
};
}
```

Registration: `Solver::add_heuristic(std::shared_ptr<BilevelHeuristic>)` before
`solve()` (forwards into `HeuristicManager`). Shared ownership: the solver keeps the object alive
for the solve; the user may keep a handle to read its own stats afterwards.

### 2.2 Context (read-only, call-scoped)

- `call_point()`, `node_depth()` (if published)
- **Original instance**: `const InstanceData&` (leader/follower blocks). Documented conventions:
  follower rows internally `≤`, follower objective stored **maximize**; helper accessors that
  return the minimize-convention view so users do not have to know.
- **KKT layout**: index ranges of x, y, λ (row duals), bound duals; pair list
  (`ComplPair`: primal side ↔ dual side) — original KKT indices only, never presolved.
- **Seeds**: LP point split into (x, y, duals) views; alternate root point when present.
- **Search state**: incumbent objective (cutoff), root dual bound, effective original-column
  bounds **only when** the hook published them (`has_valid_bounds()`), otherwise model bounds.
- **Budget**: `time_left()` (min of own cap, wall deadline), `should_stop()` (cap, wall,
  at-bound). Cooperative — we cannot preempt user code on the MIP thread.
- **Services** (optional but high value): `follower_response(x) -> (y, duals, status)` reusing
  the greedy completion LP, so a user can work in leader space only.

All references/pointers are valid only during `run()`; documented "must not retain".

### 2.3 Scheduling and budget (the core question)

**Root (`kRoot`)** — user heuristics become engines inside `RootHeuristicPass::run()`:

```
note_entry_state
[kFirst user heuristics, registration order]  -> budget_check
greedy -> check -> DVS-rootlp -> PADM -> check -> alt-seed -> check
[kLast user heuristics, registration order]   -> (no check after: last)
join lanes -> DVS-seeded -> publish/inject_best
```

Rules (decided):
1. **Own budget only.** A user engine gets its own per-call cap (`time_cap`, default
   5 % of `-t`, wall seconds, clamped to the wall deadline). Its spend is **not** charged to
   the shared pool, so a `kFirst` heuristic can never starve the built-ins, and the built-ins'
   pool latch (`stop_`) never suppresses a user heuristic. User heuristics always run, except
   on `stopped_at_bound_` (root bound attained — nothing left to gain) and the `-t` wall
   deadline.
   *Determinism:* the MIP's synthetic ticks do not see user work, so the cap is wall time;
   `ctx.effort_budget()` publishes the deterministic budget for heuristics that want to size
   their own work (iterations) deterministically. Documented as the user's responsibility.
2. Candidates go into `cands_` → participate in `have_point()`, `heur_proves_optimal()`,
   `best_point_obj()` and the single `inject_best` (best-first until accepted). So a good user
   point can still let the built-ins stop early once *their* pool is spent — that is their
   rule, not a charge.
3. **No PADM seeding.** User points never become PADM's warm start, objective cut or
   `pass_best`; greedy stays the only seed producer. `seed_improves()` measures greedy against
   built-in candidates and the incumbent only (user candidates excluded), so greedy seeds
   PADM exactly as without registrations.
   What user points *do* influence: the stop rules (`have_point()`, `heur_proves_optimal()`,
   at-bound) — a good `kFirst` point can end the built-in chain early once its pool is
   spent, which is the point of `kFirst`.
4. Once per solve, like the pass (restart re-fires `kFirstRootLp`, latched).
5. **No `kOnly`.** Running only user heuristics at the root =
   `builtin_root_heuristics(false)` (see 2.7).

**`kRootDone` second pass** — same slots, if the pass re-runs (seed moved, no incumbent).
**`kRootSepaRound`** — opt-in only (bit not in default mask); runs after greedy-sepa, skipped
once the pool is spent.
**`kNode`** — after `padm_run_node`, through `node_heur_scaffold` with
per-method counters (secs, runs, seen, backoff, nonimp); counts toward the shared node pool and
the dry-streak kill switch; respects warm-up, `node_freq`, `node_min_depth`.

**Zero registrations ⇒ byte-identical behaviour** (every new branch guarded by
`!heuristics.empty()` on `UserHeuristicState`).

### 2.4 Candidate formats (`BilevelCandidateSink`)

| Method | Input | Route |
|---|---|---|
| `submit_kkt(full)` | full KKT vector | `trySolution` directly |
| `submit_primal(x, y)` | leader + follower | duals = 0 → `trySolution`; certifier's dual repair re-derives them. Not follower-optimal ⇒ no completion ⇒ rejected |
| `submit_leader(x)` | leader only | `follower_response(x)` → assembled point → `trySolution` |

Root: submissions are buffered as `HeurCandidate{producer=kUser, tag=name}` and certified in
`inject_best`; `submit_*` returns `kQueued`. Node: certified immediately, returns
`kAccepted / kRejected` (with reason when available). Integrality pre-gate (`point_integral`)
applies to all formats. Bad sizes/NaN → `kInvalid`, nothing reaches the MIP.

### 2.5 Failure, attribution, thread-safety

- Exceptions from `run()` caught **per heuristic** (not just per call point): logged loudly,
  the rest of the portfolio continues; after N consecutive throws the method is disabled.
- New `Producer::kUser`; table row and `[heur-attr]` lines use `name()`; tree-table source
  letter = `schedule().source_letter` (default `U`; rejected if it clashes with a built-in
  letter → falls back to `U` with a warning).
- `run()` is always invoked **serially on the MIP main thread** (also under the async parallel
  tree: the hook fires at the serial pause). A heuristic may spawn its own threads but must join
  before returning. No concurrent calls on one instance.

### 2.6 Coexistence

- `Highs::setMipHeuristicHook` on the KKT model **replaces** the adapter: built-ins and user
  heuristics all go silent. Documented; the registry is the supported path.
- Built-ins off: see 2.7.
- `kCallbackMipUserSolution`: unchanged — bypassed at hook call points while the adapter is
  installed (existing rule), still active elsewhere.

### 2.7 Switching the built-in bilevel root heuristics off

New option `Options::builtin_root_heuristics(bool)`, default `true`; CLI `--no-builtin-root-heur`.
`false` switches off every **bilevel-specific root** heuristic, and nothing else:

| Off | Where |
|---|---|
| root pass engines: greedy completion + polish (`round-cand`), DVS-rootlp, PADM root, alt-seed pass, PADM lanes, DVS-seeded | `RootHeuristicPass` |
| sepa-round greedy lane, `kRootDone` re-run, DVS-nopoint | `KktHeuristics` |
| CLNS (complementarity RINS) and the root λ-overlay | `beers/mip/RootPrimal.cpp` |

Untouched: vanilla HiGHS heuristics (RINS, RENS, ziRound, shifting, FJ, …), node PADM (own option:
`bilevel_padm_node`), and user heuristics (node rounding was removed 2026-10-25).

Plumbing: CLNS and the overlay read the static `root_primal_config()` (env-only). The option
must reach them without env mutation → a HiGHS option record (`bilevel_root_heuristics`,
bool, default true) set by `Solver` on the KKT model and checked in
`RootPrimal.cpp` next to `rpc.clns` / `rpc.root_overlay`. The bilevel side checks the
`Options` value directly. Default `true` ⇒ byte-identical. Env knobs keep working (AND).
Lazy PADM/greedy/rounding instances are never built when off. Banner row shows it.

## 3. Work breakdown

1. `bilevel_heuristic.h/.cpp`: interface, context, sink (+ conventions doc block).
2. `HeuristicManager`: registry, per-method node state, failure counters.
3. `KktHeuristics`/`RootHeuristicPass`: `run_user_heuristics(slot)`, sepa/node dispatch,
   sink → `HeurCandidate` conversion, `follower_response` over `BilevelGreedy`.
4. `Solver::add_heuristic`, `on_solve_start` call; `builtin_root_heuristics`
   option + CLI flag + HiGHS option record (2.7).
5. Reporting: table rows, attribution, source letter.
6. Example `beers/examples/bilevel_user_heuristic.cpp` (standalone, registers a tailored heuristic
   next to PADM; no edits to `KktHeuristics`/MIP search).
7. Tests `beers/check/TestUserHeuristics.cpp` (`beers_user_heur_*`):
   multiple registrations + order; root and node dispatch; `kFirst` vs `kLast`; budget cap and
   `should_stop`; throwing heuristic doesn't stop others; accepted point; rejected
   **linearly-feasible-but-not-follower-optimal** point; invalid size; lifetime (context not
   retained — ASan run); `builtin_root_heuristics(false)` runs only user + vanilla heuristics
   and still solves the reference instances to their optima; default portfolio unchanged (reference optima + log diff of
   heuristics table with zero registrations).
8. Docs: section in `heuristics.md`, entry in `beers/README.md`; this plan → design doc.

## 4. Decisions

- Slots: `kFirst`, `kLast` (no `kOnly`; use `builtin_root_heuristics(false)`, 2.7).
- Budget: per-heuristic cap only (default 5 % of `-t`, wall), never charged to the shared pool;
  user heuristics always run except at-bound / wall deadline.
- No PADM seeding from user points; the seed bar ignores user candidates. User points only
  reach the built-ins through the stop rules and the shared `inject_best`. Zero registrations
  ⇒ byte-identical.
- Source letter: user-chosen, default `U`.
- API home: `Solver::add_heuristic`.
- C++ library only for v1.

## 5. Implementation record

### Where the pieces live

| Piece | Code |
|---|---|
| Interface, context/sink base classes, minimize-convention helpers | `core/bilevel_heuristic.{h,cpp}` |
| Registry (`UserHeuristic`: snapshot of `name()` / `schedule()`, validated letter, node scaffold counters, throw counter), `builtin_root_` | `core/heuristic_engine_state.{h,cpp}`, `core/heuristic_latches.h` |
| Context / sink implementations, `run_user_heuristic`, root slots (`RootHeuristicPass::run_user_slot`), `sepa_round_user`, `user_run_node`, `user_follower_response` | `core/kkt_heuristics.{h,cpp}` |
| `add_user_heuristic`, `set_builtin_root_heuristics`, node publication for kNode entries | `core/kkt_reformulation.{h,cpp}` |
| `Solver::add_heuristic`, `Options::builtin_root_heuristics`, banner row, `User heuristics` row | `core/solver.{h,cpp}`, `core/options.hpp` |
| CLI `--no-builtin-root-heur` | `beers/app/RunBeers.cpp` |
| `kSolutionSourceBilevelUser` + per-point letter, `HighsCallbackOutput::mip_node_depth`, option `bilevel_root_heuristics` | `mip/HighsMipSolverData.{h,cpp}`, `beers/mip/RootPrimal.cpp`, `lp_data/HighsCallback.{h,cpp}`, `lp_data/HighsOptions.h` |
| Tests | `beers/check/TestUserHeuristics.cpp` (ctest `beers_user_heur_*`) |

### Decisions the plan left open

- **`kRootDone` bit.** It selects participation in the end-of-root **second** pass (which only
  runs when separation moved the root point and no incumbent exists). The default mask is
  `kRoot` alone, so a default heuristic runs once at the root. The defensive late first pass
  (first-LP call point never fired) takes either bit. With the built-ins off, the second pass
  runs only when a `kRootDone` entry exists, and DVS-nopoint never runs.
- **`on_solve_start`** fires at the solver's first heuristic call point (any call point, once
  per solve), not at registration: the context needs the built model and a budget clock. Its
  seeds may therefore be non-empty.
- **Dual bound.** The context exposes `dual_bound()` = the MIP's dual bound at the call, which
  is the root bound at the root call points.
- **Seeds beyond PADM.** "User points never seed PADM" was implemented as "user points never
  seed any built-in engine" (decision: *user points only reach the built-ins through the stop
  rules and the shared `inject_best`*): `seed_improves`, the polish improvement bar and the DVS
  seeded source (and its lane comparison) all skip `Producer::kUser`.
- **One table row per root call**, objective = best submitted point (any verdict, like the
  built-ins' `found`). Node runs are counted as `name (nodes)` in the report summary.
- **Node verdicts.** `kAccepted` means certified *and* strictly better than everything in hand
  -- the incumbent and any point an earlier node engine armed in the same callback; a point that
  cannot improve is `kRejected` ("does not improve the incumbent") without certification. The
  callback buffer holds one point and a rejected offer disarms it, so the sink re-offers the
  best armed point after every rejection.
- **Node publication (review round 1).** With the built-in node engines on, the cadence is
  theirs (`padm_node_freq`) and `node_freq` counts publications. Otherwise the kNode user
  heuristics own it: `BEERS_USERSOL_NODE_FREQ` = the smallest `node_freq` among them, and
  `node_freq` counts evaluated open nodes (each fires once `node_freq` nodes have passed since
  its last fire). Same `setenv` route the built-in node engines use; the "no env mutation" rule
  of 2.7 is about the built-in switch, which uses the HiGHS option.
- **Node budget independence (review round 1; supersedes 2.3's "counts toward the shared node
  pool and the dry-streak").** Applying the root rule -- only its own budget -- at nodes too:
  user node runs have their own scaffold (`user_run_node`, not `node_heur_scaffold`) with an own
  cumulative pool (5 % of the B&B budget), own backoff and own warm-up
  (`HeuristicSchedule::node_start`, default the built-in `BEERS_NODE_HEUR_START`); they are not
  charged to or gated by the shared node pool, never touch the dry-streak bookkeeping and keep
  running after `node_heur_off_` latches. The built-in node path is unchanged, with or without
  registrations.
- **PADM lanes.** At `-j >= 2` the lanes start before the `kFirst` slot and run concurrently
  with the root user heuristics (documented in the header and guide).
- **Node PADM with the built-ins off.** Node PADM re-solves the persistent instance that root
  PADM builds; with no root PADM it would have silently never run. It now builds the instance
  (and the scale-aware opening penalty) at its first node run, so "node PADM unaffected" holds.
- **`follower_response`** runs a private `BilevelGreedy` built on the first request, with the
  HPR fallback seed **off** (new `BilevelGreedy::set_hpr_fallback`): that fallback answers with
  a *different* leader. Because greedy only returns bilevel-feasible completions, `kFailed` also
  covers "the response violates the leader's rows". It rounds integer leader columns and clamps
  `x` to its box; `FollowerResponse::leader` returns the leader actually used.
- **Source letter (review round 1).** The default is `'E'` (external), not the plan's `'U'`,
  which upstream's "Unbounded" source already prints. Every letter a built-in source prints
  (`A B C D F G H I J L N O P R S T U W X Y Z l p u z`), blanks and non-alphanumerics fall back
  to `E` with a warning. `kSolutionSourceBilevelUser` sits after `kSolutionSourceCleanup`, so
  the `-V` "Src:" key (built-in sources) is unchanged.
- **`kRootSepaRound`** follows the lane's own gates (root pass attempted, a published point,
  the shared pool not spent -- read, never charged) but not its greedy-only or face-dedup gates.
  Review round 2: the lane's candidate and the user candidates share ONE vector and ONE
  `inject_best` (a second injection could overwrite or disarm the lane's armed point), and each
  heuristic has a cumulative sepa pool of one call cap over all rounds.
- **Certification at the end of a root call (review round 2).** Queued user points are
  certified when `run()` returns (best first, verdict memoised in `c.cert`); only accepted ones
  count in `have_point` / `best_point_obj` / `heur_proves_optimal` / the pass-found flag, so an
  uncertified or rejected user point can never starve a built-in engine (the PADM no-point cap,
  the DVS-lane early fallback, the budget latch, DVS no-point). Rejected ones stay out of
  everything; the table row reports the best accepted objective.
- **Bounded certification (review round 3).** Certifying every queued point cost one repair LP
  each (400 points on a 0.05 s cap measured 1.67 s on bmilplib_410_8). Now: best first, stop
  at the first acceptance, and stop once the call's cap or the deadline has passed (the best
  point is always tried unless the deadline is gone; the rest are dropped). The armed point is
  then the call's best accepted one, and the round's single `inject_best` (root and sepa)
  re-offers candidates best-first, so the point left armed when the callback returns is the
  best accepted candidate of the round. ctest `beers_user_heur_flood` holds this.
- **Deterministic services (round 4, owner-approved).** In deterministic mode (`BEERS_DETERMINISTIC`, the default) the solver's own
work for your heuristic -- `follower_response` and the certification of your submissions -- is
tick-budgeted: both draw on an account of the call's cap in effort seconds, the follower LPs
are interrupted in simplex ticks, and the slot-end certification stops on the repair LPs'
ticks (`HighsCallbackInput::user_solution_cert_ticks`) plus one tick per KKT nonzero for the
non-simplex part of each certification (postsolve, feasibility check), with the `-t` deadline
as the only wall stop. Your `run()` is measured in wall time: a run is reproducible as long as no wall cap
(per-call cap, node / sepa pool, `-t`) binds. For reproducible runs, bound your own work by
iteration counts and treat the cap as a safety net. (`ctest beers_user_heur_det` runs such a
heuristic with the machine loaded and requires identical verdicts, objective and nodes.)
  Implementation: `BilevelGreedy::set_tick_budget` interrupts each of the response's LPs with a
  simplex-interrupt callback once the run's ticks reach the budget (as
  `PadmBlock::solve`), the wall limit kept as the built-ins' safety net (the
  `-t` deadline and `kHeurWallFactor` x the budget, floored at 1 s); the certifier reports the
  dual-repair LP's ticks (its `LambdaCleanupWorker::ticks()` delta) back through
  `HighsCallbackInput::user_solution_cert_ticks`. The per-nonzero floor exists because a
  certification that never reaches a repair LP costs no simplex ticks (measured ~1.2 ticks per
  nonzero of wall at the reference rate on bmilplib_410_8); without it a flood of such points
  was unbounded in det mode. Outside deterministic mode both stay on wall
  time. The per-call cap, `run()` time and the node / sepa pools stay wall-charged safety nets.
- **Round 5.** A 1-tick-per-nonzero floor left det-mode certification unbounded on small
  models (5000 points on a 0.05 s cap were all certified on hp1 / miblp / general20). Now: a
  hard limit of 64 certifications per call (`kUserMaxCertifications`, both modes, also on
  the unexamined user candidates one `inject_best` may certify) and a per-certification charge
  of 5000 + (nnz + cols + rows) ticks plus the repair LP's. Measured, 5000 infeasible
  broken-pair points on a 0.05 s cap, det mode: hp1 64 certified, 0.017 s; miblp 64, 0.007 s;
  general20 64, 0.013 s; bmilplib_410_8 32 (the tick account binds first), 0.18 s (row times
  include the 5000 submissions). In det mode the effort account is always the full call cap
  (the wall-charged sepa / node pool leftovers made it load-dependent from the second call).
  In wall mode the certification has its own allowance of one cap measured from the end of
  `run()`. The private greedy's interrupt callback is removed after each solve.
- **PR review (#9).** `submit_primal` completes the duals itself (an LP at the fixed primal
  point; the certifier's repair is pair-based and never ran on the SD-exact path, so every
  such submission was refused); `follower_response` reports the leader objective with its
  constant and never answers a different leader (the corner seed is off for the service);
  immediate node certifications draw on the call's effort account and the per-call count
  limit like the root's.
- **PR review (#9), second pass.** Every `submit_*` refuses a value at or beyond the model's
  `infinite_bound` as `kInvalid` (HiGHS would refuse it as a bound and keep the completion LP
  at the previous request, which then came back as this submission), and a refused LP update
  rejects instead of solving. The dual completion never starts at or past the `-t` deadline,
  and its wall stop is clamped to it also in deterministic mode (`beers_user_heur_primal`,
  `beers_user_heur_primaldeadline`).
- **PR review (#9), third pass.** `follower_response` no longer adopts the effective
  (presolve-derived) bounds: they follow from the whole KKT model, leader rows included, and
  can cut off the follower's optimum at a leader with no bilevel-feasible point, where the
  service returned a non-optimal `y` as `kOk`. `beers_user_heur_respopt` compares every `kOk`
  response against an independently solved follower LP (201 leaders on general20, the box
  corners on hp1). It passes before the fix too: no vendored instance hits the case (only
  general20-20-10 publishes a tighter follower bound at all), and the reviewer's 4-variable
  example is solved by presolve before any heuristic call point.
- **`restore_user_node_env`** runs from a scope guard around `run_mip` (also on a throw);
  `follower_response` uses the time actually left (no 0.05 s floor; `kFailed` below 1 ms).
- **Late first pass call point (review round 2).** Each entry is told the bit it registered
  for (`kRoot` when it has both), not `kRoot` blindly.
- **Environment hygiene (review round 2).** The user-owned cadence restores
  `BEERS_USERSOL_NODE_FREQ` after `run_mip` (previous value or unset); the built-in branch is
  unchanged.
- **Lazy node-PADM build** failures are latched (not retried every fire).
- **`-r mip-lp`**: like the built-ins, user heuristics were dropped with a warning under
  `-r mip-lp` when the leader had integer columns; since issue #104 they run there (the KKT
  layout is the same, `follower_response` rounds the integer leader columns).
- **The KKT objective** of a candidate is the model's linear objective plus offset (the KKT
  model of an LP-LP instance is linear).
- **The `kFirst` budget check.** After a `kFirst` slot that ran, `budget_check()` is taken as
  the plan's diagram shows; since user time is not charged, it can only latch on the wall
  deadline (or a pool already spent at entry). It is not taken when no `kFirst` entry ran.

### Verification

- Byte identity, zero registrations, default options: the pre-feature commit (`a4e2923`) and
  this branch were built side by side and `beers -t 60` run on all 36 vendored
  instances (`beers/check/instances`, all but `malformed/`); the logs compared after masking
  timing figures only (`*s`, `(x.xx)`, the table's time column, `P-D integral`): **0
  differences** in objective, nodes, heuristics table or any other line, with and without `-V`.
  At `-j 2` the comparison is not meaningful -- two runs of the *same* pre-feature binary
  already differ there (parallel tree).
- ctest `beers_user_heur_*` (23 cases) and the whole `-R beers` suite pass; the round-1 cases also
  passed under an AddressSanitizer build (the plan's lifetime check).
- `beers_user_heur_bogus` (a rejected integral point below the root bound leaves the built-in log
  unchanged) is a no-regression check: reverting the "accepted only" rule did not change any
  vendored instance's log, because their built-in decisions are not sensitive to `have_point`.

