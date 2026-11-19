# Brief: give the root heuristic pass a shape

## Target

`KktHeuristics::root_portfolio_pass` (`highs/bilevel/core/kkt_heuristics.cpp`) is **892 lines
with 15 capture-all lambdas** over **10 mutable locals**. The concepts are clear and already
documented — a sequence of engines run under one soft wall budget, ordered by the coupling
gate, each able to end the rest — but the code expresses them as nested closures sharing
mutable state, so the ordering and the stop conditions are only discoverable by reading all 892
lines in order.

Make the pass an object whose methods are the engines, and whose members are the state the
closures currently capture:

```
class RootHeuristicPass {        // one sweep over the engines, at one call point
 public:
  void run();                    // the ordered calls, and the budget checks between them
 private:
  bool run_greedy();             // was run_greedy_completion  (+ polish_and_push)
  bool run_dvs_lane();           // was run_dvs_rootlp
  bool run_padm();               // was run_padm_primary / run_padm_alt
  bool run_dvs_seeded();         // was the dvs_root() tail
  // the state the lambdas capture today
  Real  best_;                   // was padm_pass_best / best_point_obj()
  std::vector<HeurCandidate> candidates_;
  bool  stop_;                   // was chain_stop
  StopReason why_;               // today: implicit in which flag was set
  …budget, seeds, gap tolerances
};
```

`run()` should read as the list of engines with the budget checks between them — roughly 20
lines. Each engine's long GUARD BLOCK comment then documents *that engine*, where it is
enforceable, instead of warning the next reader about a wiring trap three hundred lines away.

## Naming — decided, do not re-litigate

* **Not `chain`.** It is this repository's own coinage (it entered with "one SOFT budget for the
  root-heuristic chain"), it is not MIP vocabulary, and it is ambiguous exactly here: outputs
  *do* chain — the polished greedy point becomes PADM's seed — so "chain" reads as that rather
  than as the sequence-with-early-stop it is meant to name.
* **Use `pass`.** The field's term for one sweep over the primal heuristics at a point in the
  search is a *pass* or a *round* — SCIP runs a heuristics loop by plugin priority; this fork's
  own MIP side already calls the native one `runRootHeuristicsPass`. `pass` is also already in
  the current function's name, so nothing new is introduced.
* **Drop `portfolio`** from the name. The parallel PADM portfolio was deleted; what remains is a
  sequence, and the word now misleads. `root_portfolio_pass` → `run_root_heuristic_pass`, or
  just the `RootHeuristicPass` object's `run()`.
* In prose, "the heuristic round" is the phrase a SCIP or Gurobi reader recognizes. Avoid
  "`…State`" suffixes — they attract grab-bags.

## Constraints

* **Pure extraction. Do not reorder the engines, retune a budget, or change a gate.** The
  ordering and the budget interactions are measured results (`heuristics.md`, the
  budget-redesign record), and several were chosen against plausible alternatives — e.g.
  greedy-first is the only order, and the coupling gate disables greedy rather than reordering
  it. A refactor that "improves" the order is a different piece of work with a different
  measurement.
* **Determinism.** No wall-clock quantity may enter a decision that is not already keyed on one.
  Note the pass legitimately mixes both: budgets are tick-denominated (`HBS_DETERMINISTIC`,
  default on) while the chain's safety clamp is wall. Keep each where it is.
* **The stop conditions are the risk.** Today `chain_stop`, `stopped_at_bound` and the budget
  check interact through shared flags, and at least one past bug came from exactly that: a
  99.93%-gap point latched the stop and denied PADM its no-point cap override, shipping the bad
  point. When these become members, preserve the current predicate *exactly*, including that
  the stop bar is "holding a point good enough to stop on", not "holding a point".
* **Attribution reporting must not change.** The Heuristics table (engine, objective, time) is
  how every measurement in `heuristics.md` was taken; a change in which engine is charged for
  what invalidates comparisons against the record.

## Verification

Behaviour-identical is the bar, and it is checkable:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release    # do NOT suppress configure output
cmake --build build -j8
ctest --test-dir build -R hbs                     # 64 tests, all must pass
```

Then diff full solver output before/after on a handful of instances from different families and
require that **every objective, every Heuristics-table row's objective, the node count and the
status match**; only wall-time columns and the P–D integral may differ. Two traps, both hit in
this session:

* a failed `cmake` configure plus `&&` plus a grepped build log plus an unconditional `echo`
  reports a clean run while testing a **stale binary**. Check the binary's mtime, or just do not
  suppress configure output.
* `ctest` passing proves nothing if the build did not run.

Heuristic timing is instance-sensitive, so a wider run (the curated set, if you have it) is
worth more here than on a pure plumbing change — engines that sit near a budget boundary can
flip on timing alone, and you need to be able to tell that apart from a wiring error.

## Where things are

* `highs/bilevel/core/kkt_heuristics.cpp` — `root_portfolio_pass` at ~534–1425; the engine
  bodies it calls (`greedy_compute_root`, `padm_run_root`, `dvs_from_rootlp`, `dvs_root`,
  `polish_candidate`, `inject_best`) are already separate and stay as they are.
* `highs/bilevel/core/heuristic_manager.h` — `HeuristicManager` owns the state that outlives a
  single pass (seeds, dry streaks, spend counters, `configure_root_engines`'s flags). Decide
  deliberately for each member whether it belongs to the pass or to the manager; the pass should
  own only what dies with it.
* `highs/mip/HighsMipHeuristicHook.h` — the call points the pass is invoked from, and the
  reason there are several.
* `highs/bilevel/docs/heuristics.md` — the engines, the gates, and the measured verdicts behind
  each default. Read the budget-redesign section before touching a budget.
* `highs/bilevel/docs/architecture_flow.html` — the flow as documented, including the engine
  order this refactor must preserve. Update it if a name changes.

Establish the current behaviour yourself rather than trusting this list.

## Scope

Structural only. Out of scope: the engine implementations, the budget values, the gate
thresholds, the call points, and the node-level re-fire path. If the extraction surfaces a
latent bug — a predicate that does not do what its comment says — report it rather than fixing
it in the same change, so the behaviour-identical claim stays checkable.
