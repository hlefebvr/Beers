# User-defined bilevel heuristics — implementation plan (issue #3)

Status: **draft for iteration**. Branch `feat/user-heuristics`.

## 1. Where we are

One `HighsMipHeuristicHook` (`KktReformulation::HeurHookAdapter`) → `KktHeuristics::run_heuristics`,
a hard-wired switch over four call points:

| Call point | Built-in flow today | Budget |
|---|---|---|
| `kFirstRootLp` | `RootHeuristicPass::run()`: greedy → *check* → DVS-rootlp → PADM → *check* → alt-seed pass → *check* → join PADM lanes → DVS-seeded → `inject_best` | ONE soft pool (`HBS_HEUR_POOL_FRAC`=5 % of `-t`), checked **between** engines; latch = over pool **and** good point in hand, or wall deadline; `stopped_at_bound_` short-circuit. Once per solve. |
| `kRootSepaRound` | greedy only, while no incumbent | same pool, face dedup |
| `kRootDone` | second pass iff seed moved and no incumbent; DVS-nopoint | same pool |
| `kNode` | warm-up 5 s → `padm_run_node`, `round_run_node` via `node_heur_scaffold` | per-engine wall pool (5 %), shared node pool (2 %), exponential backoff on dry runs, global dry-streak kill switch |

Certification is already sound: `trySolution` → `certifyUserSolution` checks bounds, rows,
integrality **and complementarity** on the full KKT vector, with dual re-derivation at fixed
primal (`repairAtFixedPrimal`). A point that is linearly feasible but not follower-optimal has no
KKT completion → rejected. User heuristics must go through this path and nothing else.

## 2. Design

### 2.1 Public interface (`highs/bilevel/core/bilevel_heuristic.h`, new)

```cpp
namespace highs::bilevel {

enum class HeuristicCallPoint : unsigned { kRoot = 1, kRootSepaRound = 2, kRootDone = 4, kNode = 8 };

enum class RootSlot { kFirst, kLast };      // relative to the built-in root pass

struct HeuristicSchedule {
  unsigned call_points = unsigned(HeuristicCallPoint::kRoot);   // bitmask
  RootSlot root_slot   = RootSlot::kLast;
  double   time_cap    = 0;     // wall seconds per call; 0 => 5 % of -t (see 2.3)
  char     source_letter = 'U'; // tree-table "Src" letter for its accepted points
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

Registration: `HiGHSBilevelSolver::add_heuristic(std::shared_ptr<BilevelHeuristic>)` before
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
5. **No `kOnly`.** Running only user heuristics = switching the built-ins off through their
   existing knobs (see 2.6).

**`kRootDone` second pass** — same slots, if the pass re-runs (seed moved, no incumbent).
**`kRootSepaRound`** — opt-in only (bit not in default mask); runs after greedy-sepa, skipped
once the pool is spent.
**`kNode`** — after `padm_run_node`/`round_run_node`, through `node_heur_scaffold` with
per-method counters (secs, runs, seen, backoff, nonimp); counts toward the shared node pool and
the dry-streak kill switch; respects warm-up, `node_freq`, `node_min_depth`.

**Zero registrations ⇒ byte-identical behaviour** (every new branch guarded by
`!user_heuristics_.empty()`).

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
| CLNS (complementarity RINS) and the root λ-overlay | `highs/mip/HighsRootPrimal.cpp` |

Untouched: vanilla HiGHS heuristics (RINS, RENS, ziRound, shifting, FJ, …), node PADM / node
rounding (own knobs: `padm_node_freq(0)`, `HBS_ROUND_NODES`), and user heuristics.

Plumbing: CLNS and the overlay read the static `root_primal_config()` (env-only). The option
must reach them without env mutation → a HiGHS option record (`mip_bilevel_root_heuristics`,
bool, default true) set by `HiGHSBilevelSolver` on the KKT model and checked in
`HighsRootPrimal.cpp` next to `rpc.clns` / `rpc.root_overlay`. The bilevel side checks the
`Options` value directly. Default `true` ⇒ byte-identical. Env knobs keep working (AND).
Lazy PADM/greedy/rounding instances are never built when off. Banner row shows it.

## 3. Work breakdown

1. `bilevel_heuristic.h/.cpp`: interface, context, sink (+ conventions doc block).
2. `HeuristicManager`: registry, per-method node state, failure counters.
3. `KktHeuristics`/`RootHeuristicPass`: `run_user_heuristics(slot)`, sepa/node dispatch,
   sink → `HeurCandidate` conversion, `follower_response` over `BilevelGreedy`.
4. `HiGHSBilevelSolver::add_heuristic`, `on_solve_start` call; `builtin_root_heuristics`
   option + CLI flag + HiGHS option record (2.7).
5. Reporting: table rows, attribution, source letter.
6. Example `examples/bilevel_user_heuristic.cpp` (standalone, registers a tailored heuristic
   next to PADM; no edits to `KktHeuristics`/MIP search).
7. Tests `check/bilevel/TestUserHeuristics.cpp` (`hbs_user_heur_*`):
   multiple registrations + order; root and node dispatch; `kFirst` vs `kLast`; budget cap and
   `should_stop`; throwing heuristic doesn't stop others; accepted point; rejected
   **linearly-feasible-but-not-follower-optimal** point; invalid size; lifetime (context not
   retained — ASan run); `builtin_root_heuristics(false)` runs only user + vanilla heuristics
   and still solves the reference instances to their optima; default portfolio unchanged (reference optima + log diff of
   heuristics table with zero registrations).
8. Docs: section in `heuristics.md`, entry in `highs/bilevel/README.md`; this plan → design doc.

## 4. Decisions

- Slots: `kFirst`, `kLast` (no `kOnly`; use `builtin_root_heuristics(false)`, 2.7).
- Budget: per-heuristic cap only (default 5 % of `-t`, wall), never charged to the shared pool;
  user heuristics always run except at-bound / wall deadline.
- No PADM seeding from user points; the seed bar ignores user candidates. User points only
  reach the built-ins through the stop rules and the shared `inject_best`. Zero registrations
  ⇒ byte-identical.
- Source letter: user-chosen, default `U`.
- API home: `HiGHSBilevelSolver::add_heuristic`.
- C++ library only for v1.
