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
  double   time_cap    = 0;     // seconds per call; 0 => default (see 2.3)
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

Rules:
1. Each user engine's own cap = `heur_budget(time_cap or default, floor, …)`;
   default `time_cap` = the pass's pool size (5 % of `-t`). Spend is **charged to the shared
   pool** (`charge_heur_spent`), so a slow `kFirst` heuristic that finds a good point can latch
   the chain and skip later built-ins — exactly like greedy does today.
2. A user engine is **not** suppressed by the soft-pool latch (`stop_`) — the user asked for it.
   It *is* skipped on `stopped_at_bound_` and on the wall deadline. *(Open question Q2.)*
3. Its candidates go into `cands_` → participate in `have_point()`, `heur_proves_optimal()`,
   `best_point_obj()` and the single `inject_best` (best-first until accepted).
4. Not a PADM seed in v1 (greedy keeps that role). *(Q4.)*
5. Once per solve, like the pass (restart re-fires `kFirstRootLp`, latched).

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
  letter: a new `kSolutionSourceUserHeuristic` (`U`) — *(Q5)*.
- `run()` is always invoked **serially on the MIP main thread** (also under the async parallel
  tree: the hook fires at the serial pause). A heuristic may spawn its own threads but must join
  before returning. No concurrent calls on one instance.

### 2.6 Coexistence

- `Highs::setMipHeuristicHook` on the KKT model **replaces** the adapter: built-ins and user
  heuristics all go silent. Documented; the registry is the supported path.
- `kCallbackMipUserSolution`: unchanged — bypassed at hook call points while the adapter is
  installed (existing rule), still active elsewhere.

## 3. Work breakdown

1. `bilevel_heuristic.h/.cpp`: interface, context, sink (+ conventions doc block).
2. `HeuristicManager`: registry, per-method node state, failure counters.
3. `KktHeuristics`/`RootHeuristicPass`: `run_user_heuristics(slot)`, sepa/node dispatch,
   sink → `HeurCandidate` conversion, `follower_response` over `BilevelGreedy`.
4. `HiGHSBilevelSolver::add_heuristic`, `on_solve_start` call.
5. Reporting: table rows, attribution, source letter.
6. Example `examples/bilevel_user_heuristic.cpp` (standalone, registers a tailored heuristic
   next to PADM; no edits to `KktHeuristics`/MIP search).
7. Tests `check/bilevel/TestUserHeuristics.cpp` (`hbs_user_heur_*`):
   multiple registrations + order; root and node dispatch; `kFirst` vs `kLast`; budget cap and
   `should_stop`; throwing heuristic doesn't stop others; accepted point; rejected
   **linearly-feasible-but-not-follower-optimal** point; invalid size; lifetime (context not
   retained — ASan run); default portfolio unchanged (reference optima + log diff of
   heuristics table with zero registrations).
8. Docs: section in `heuristics.md`, entry in `highs/bilevel/README.md`; this plan → design doc.

## 4. Open questions

- **Q1 Slots.** Only `kFirst`/`kLast`, or also `kReplaceBuiltins` (run only user heuristics)?
- **Q2 Budget latch.** Should `kLast` user heuristics run even when the built-ins already latched
  the pool (recommended: yes, own cap bounds them), or obey the latch like built-ins?
- **Q3 Default cap.** Pool size (5 % of `-t`) per call, or an explicit required value?
- **Q4 Seeding.** Should a `kFirst` user point become PADM's warm start/cut (like greedy) in v1?
- **Q5 Reporting.** New source letter `U`, or reuse an existing one?
- **Q6 API home.** `HiGHSBilevelSolver::add_heuristic` (recommended) vs `KktReformulation`.
- **Q7 Exposure.** CLI cannot load user code; is a C++-library-only API fine for v1 (no
  plugin loading, no Python)?
