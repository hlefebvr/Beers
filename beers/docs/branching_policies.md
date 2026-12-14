# Complementarity branching policies

How to add a new rule for choosing **which complementarity pair to branch on**, worked
through on one example: *branch on the violated pair with the smallest index*.

The interface and registry live in
[`beers/mip/ComplementarityBranching.h`](../mip/ComplementarityBranching.h);
its header comment is the reference, and this page is the walkthrough. Integer branching
is not affected: it is upstream HiGHS code, and pair branching only runs at a node where
no integer column was selected.

---

## 1. What a policy does, and what it does not

At a node where every integer is integral but some complementarity pairs are violated,
`HighsSearch::branch()` calls the **engine** (`HighsSearch::complementarityBranch`). The
engine:

0. asks the **branching-point strategy** which point to build the candidates from: the
   node LP point, or another point of the node LP's optimal face (section 7);
1. asks the node relaxation for the ranking lambda (`branchingDuals`; the default
   relaxation runs λ-cleanup), which may prune the node or find an incumbent;
2. builds the list of **candidates** at that point: every pair that fails the leaf test
   `min(|s|, |λ|) > feastol` *and* whose primal-side child would strictly tighten the
   local domain (flipping the pin side where only the other side tightens);
3. builds the list of **promoted** pairs: open pairs that root probing found valuable,
   offered only next to at least one candidate;
4. asks the **policy** to pick one entry from one of the two lists;
5. carries out the branch: sets the bound change, the sibling child (`λ := 0`) and the
   branching points the pseudocosts learn from.

The policy only does step 4 (the strategy only step 0). It returns an **index**, never a bound change. So it can't
create a child that changes nothing, can't drop a violated pair, and can't produce an
unsound disjunction. Those guarantees stay with the engine.

If the policy returns nothing usable (it abstains, or the index is out of range) while
candidates exist, the engine branches on the max-product candidate anyway. A broken
policy can make the search slow, but it can't make it wrong.

## 2. What a policy sees

`select()` receives a read-only `ComplBranchContext`:

| Field | Meaning |
|---|---|
| `candidates` | Violated, branchable pairs, in ascending `pair_index` order. Never empty when `select()` is called. |
| `promoted` | Probe-promoted open pairs, best first. Usually empty. |
| `cleaned_dual` | λ-cleanup's canonical duals, indexed by `pair_index`; `nullptr` unless cleanup ran at this node. |
| `pseudocost` | This search's pseudocosts (`nullptr` in unit tests). |
| `localdom` | This search's local domain (`nullptr` in unit tests). |
| `depth` | Branching depth of the node. |
| `feastol` | The tolerance the candidate filter used. |
| `point` | The column values the candidates were built from (`nullptr` in unit tests). |
| `strategy_point` | `point` is the branching-point strategy's point, not the node LP point. Always `false` with strategy `node`. |

Each `ComplBranchCandidate` carries:
- `pair_index`: the flat pair index. Column pairs come first (`[0, #column pairs)`), then
  row pairs.
- `value`: a `ComplementarityPairValue` with the primal and dual values clamped to the
  local domain, the violation, and the pin the engine will impose.
- `pin_flipped`: whether the engine flipped the pin side.
- The local bounds of the primal side (column or row) and of the dual column.

**Stay inside the context.** Its `const` is shallow: `HighsDomain` and `HighsPseudocost`
hold pointers back into the solver. Reaching the global domain, the incumbent or the
pools through them is outside the contract. In the parallel tree it is also an
unsynchronised read of state other workers write.

## 3. The example: smallest index first

The policy scans the candidates and returns the one with the smallest `pair_index`.
Because candidates already arrive in index order this is always entry 0, but the loop
does not rely on that, so the rule keeps its meaning if the order ever changes.

```cpp
#include "mip/ComplementarityBranching.h"

class SmallestIndexPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "smallest-index"; }

  ComplBranchSelection select(
      const ComplBranchContext& ctx) override {
    ComplBranchSelection sel;  // empty = abstain
    for (size_t k = 0; k < ctx.candidates.size(); ++k) {
      const HighsInt pair = ctx.candidates[k].pair_index;
      if (sel.empty() || pair < ctx.candidates[(size_t)sel.index].pair_index) {
        sel.source = ComplBranchSelection::Source::kViolated;
        sel.index = (HighsInt)k;
        sel.score = -(double)pair;  // diagnostic only (BEERS_BRANCH_TRACE)
      }
    }
    return sel;
  }
};

const ComplementarityBranchingPolicyRegistrar kSmallestIndexRegistrar(
    "smallest-index", "branch on the violated pair with the smallest index",
    [] {
      return std::unique_ptr<ComplementarityBranchingPolicy>(
          new SmallestIndexPolicy());
    });
```

This exact code is compiled and run by `beers/check/TestComplementarityBranching.cpp`
(between the `[doc-example-begin]` / `[doc-example-end]` markers, test case
`compl-branching-doc-example-smallest-index`). If you change one, change the other.

Notes on the example:
- **`score`** is only printed by `BEERS_BRANCH_TRACE`; the engine never reads it.
- **No promotion.** The built-in rules end with `complBranchPromote(ctx, sel)`, which
  swaps a non-empty selection for the first promoted pair. A custom rule only promotes if
  it calls that stage itself. Add `complBranchPromote(ctx, sel);` before `return sel;` to
  get the built-ins' behaviour.
- **Reusable stages.** `complBranchArgmax` (with a scorer such as
  `complBranchScoreProduct`), `complBranchCleanupRerank` and `complBranchPromote` are
  public, so a rule can be "built-in X with a different scorer" in a few lines.
  `ComplBranchingScoredPolicy` composes them.
- **State.** A policy object may keep state (counters, per-pair history). One instance
  exists per `HighsSearch`, which means per worker and per heuristic dive. It is created
  on the first pair branch and discarded on every restart, because restarts re-presolve
  and renumber pairs. It is never shared between threads, so its own members need no
  locking.

## 4. Registering it

A rule becomes selectable once it is in the registry under a name. There are two ways.

### a) From application code (out of tree)

Link against `libbeers` and register before `Highs::run()`, with either the static
`ComplementarityBranchingPolicyRegistrar` shown above or an explicit call:

```cpp
ComplementarityBranchingPolicyRegistry::registerPolicy(
    "smallest-index", "branch on the violated pair with the smallest index",
    [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
             new SmallestIndexPolicy()); });
```

Names are case-insensitive and surrounding spaces are ignored: `Highs::setOptionValue`
lowercases string option values, so the registry normalises names the same way.
`"Smallest-Index"` and `"smallest-index"` are one name.

`registerPolicy` returns `false` and changes nothing for an empty name, an empty factory,
or a name already taken (in any case). The four built-ins can't be replaced. A factory must not return
`nullptr`; if it does, the engine warns and uses the int rule's built-in.

### b) As a built-in of the library (in tree, so `beers` can use it)

The stock `beers` binary only knows the rules compiled into it. To ship the rule,
add the class to `beers/mip/ComplementarityBranching.{h,cpp}` and one entry next to
the four existing ones in `registry()` in the .cpp:

```cpp
r->entries["smallest-index"] = {
    "branch on the violated pair with the smallest index",
    [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
             new SmallestIndexPolicy()); },
    /*seeds_pseudocost_from_probe=*/false};
```

Prefer this over a static registrar object inside the library: when `libbeers` is built
as a static library, the linker drops an object file that nothing references, and a
registrar in it would never run. The `registry()` table cannot be dropped.

Neither way touches `HighsSearch`.

## 5. Selecting it

```cpp
highs.setOptionValue("bilevel_complementarity_branching_policy", "smallest-index");
```

```bash
beers -i model -o bilevel_complementarity_branching_policy=smallest-index
```

- **Empty value (the default):** `max-product`. (The integer option
  `mip_complementarity_branching_rule`, 0–3 for the four built-ins, was removed on
  2026-11-30; setting it stops the run with an error that names this option.)
- **Unknown name:** a warning at MIP set-up, once per solve, then `max-product` is used.
- **Checking it took effect:** with `-V`, the `[config]` line prints the resolved
  `policy=`.

`seeds_pseudocost_from_probe` (the last argument of `registerPolicy`) asks the root
probe to warm-start the pseudocosts, as the built-in `probe` rule does. Only set it for
a rule that reads `ctx.pseudocost`.

## 6. Testing a new rule

- **Unit level.** Build a candidate list by hand, wrap it in a
  `ComplBranchContext`, call `select()` and check the index. The `colCand` and
  `rowCand` helpers in `TestComplementarityBranching.cpp` do this.
- **End to end.** Solve a small pair model with the rule selected and compare against an
  optimum enumerated over all pair sides (`enumerateOptimum` in the same file). A rule
  can change the tree, never the optimum.
- **Effect on the tree.** `beers/check/compl_branching_ab.sh <binary> <outdir>` runs
  the vendored benchmark instances for every built-in rule and writes one summary line
  per run (nodes, bounds, a hash of the decision trace). With `EXTRA_POLICY=1` it also
  runs each rule by name through `bilevel_complementarity_branching_policy`; add your rule's
  name to that loop (the `-b` flag only knows the four built-ins) to compare it against
  them. Run with `BEERS_BRANCH_TRACE=1` to see every pair decision.

## 7. Branching-point strategies

The node LP returns one vertex of its optimal face, and on pair models which vertex is
pivot-order luck. A **branching-point strategy** (`ComplementarityBranchingPointStrategy`
in the same header) may replace it, for branching only, by another point. Strategy and
policy are selected independently, so any strategy composes with any policy:

```bash
beers -i model -o bilevel_complementarity_branching_point=face \
               -o bilevel_complementarity_branching_policy=smallest-index
```

| Strategy | Point | λ-cleanup while the point is used |
|---|---|---|
| `node` | the node LP point; no auxiliary LP | ordinary |
| `face` | the face-canonical point at every pair-branching node with an Optimal node LP outside heuristic dives | skipped |
| `auto` | decides once per solve, at the first tree branching, between `node` and `face` | skipped when on |

The option `bilevel_complementarity_branching_point` is empty by default, which means `auto`. The `literature` preset sets it to `node` so paper 1 does not use the Beers face-canonical selector; literature runs before 2026-11-20 inherited `auto`.
[solver_options.md](solver_options.md) lists the selector's rules (constants). With `node`, every policy receives exactly the
inputs it received before strategies existed.

**When `auto` chooses `face`.** All of: the model has row pairs, no free column, at least two
coupled follower rows (row pairs with at least three nonzeros), a finite bound on both sides of
every pair's dual column in the node's domain, an incumbent at the first tree branching, and at least 30 violated
pairs at that node's canonical point. No input depends on which optimal vertex the node LP
returned: the gates read the model and the bounds presolve and propagation derived for it, and
the canonical point minimises a fixed objective over the
optimal face, which any optimal dual identifies in full. The vertex's own violated pairs are
logged but not used. On multidimensional knapsack interdiction the vertex's count moves with
the vertex the LP returns while the canonical count stays put (OR5x500-0.25_8.dat-50: 163 to
238 at the vertex against 182 to 185 at the canonical point over five seeds; OR30x250-0.50
instances: canonical to vertex ratios from 0.96 to 1.12 between the seeds of one instance), and a run's tree with `face` on
does not follow that ratio, so a test on the ratio decides by the LP's pivot path.

The bounded-dual condition separates the two kinds of models on which `face` was measured.
Where a pair dual has no finite bound (the general bilevel models derived from MIPLIB: ic97,
lseu, p0548, pg5, p2756), the face extends along dual directions the LP leaves open; the
face objective sets those duals to zero, so the canonical point resolves pairs the vertex
violates rather than exposing new ones, and `face` then ranks a nearly complementary point
without the λ-cleanup and loses. Where every pair dual is boxed (multidimensional knapsack
interdiction: the derived dual bounds box the link duals, propagation through stationarity the
knapsack-row duals), it wins. The coupled-row condition keeps `face` off knapsack
interdiction, whose duals are boxed too: with one follower knapsack row the face rule loses.

The incumbent condition is there because
`face` skips the λ-cleanup and with it the overlay incumbent of a node whose cleaned duals
resolve every pair; on models whose incumbents come from that overlay, `face` without an
incumbent finds none. "An incumbent" is read as a finite upper limit, so an objective cutoff
set by the user counts as one. The decision is taken once per solve: an incumbent found later
does not turn `face` on. So a model whose root heuristics find nothing branches on the node
point for the whole solve, even if the overlay delivers an incumbent at that very node, and
on models whose root heuristics succeed only on some seeds the choice varies with the seed.
Deferring the decision until an incumbent exists is the alternative; it is not measured.
The measurements are in [solver_options.md](solver_options.md); ctests
`beers_branching_point_auto_no_incumbent`, `beers_branching_point_auto_incumbent` and
`beers_branching_point_auto_unbounded_duals`.

**What the strategy decides and what it does not.** `prepare()` returns a point (or none)
and the cleanup behaviour for it (`kRun`, `kSkip`). The engine keeps the
rest:

- It ignores an unusable point (wrong size, a non-finite entry) and builds the candidates
  from the node point.
- A point the strategy reports as resolving every pair is tried as an incumbent:
  `complementarityFeasible` on the point, then `addIncumbent`, which certifies it in the
  original space. If the node bound then reaches the incumbent the engine prunes the node by
  bound; otherwise it branches from the node point.
- Candidates built from a strategy point pass the same leaf test and the same
  strict-tightening guards (with the side-aware pin flip). Each child pair is therefore
  still the original disjunction {primal side pinned at its reference} or {dual := 0}. If
  none is branchable there, the engine rebuilds the candidates from the node point and drops
  the cleanup ranking.
- Rejected-leaf branching (issue #36) always evaluates its pairs at the node point. They
  are the pairs the original-space check rejected at that point, and a strategy point was
  never checked in the original space. A rejected leaf may still branch on strategy-point
  candidates when the strategy point violates pairs: every such pair is a valid dichotomy.
- If the auxiliary solve fails (not Optimal, iteration or time limit, objective check
  failed), the strategy proposes no point and the node takes the ordinary path.

The strategy reaches the LP only through `ComplBranchPointLp`, which the engine
implements over the node relaxation's joint LP (`JointLpPointService`,
`HighsLpRelaxation::faceCanonicalPoint`). A node relaxation without a joint LP
([node_relaxation.md](node_relaxation.md)) gives the strategy no LP service, and the strategy
proposes the node point. The face
LP is an LP on its own solver object built with the MIP's node-LP engine options (`BeersObjectLp::setUpRouted`). Every solve carries the MIP's remaining time, the
relaxation's remaining work deadline and an iteration limit (`BEERS_FACE_CANON_ITERS`,
20000). On `highs` it is hinted so that the backend's Beers LP cleanup lane may answer it.

**The face-canonical point and its tolerances.** The face is identified from the node LP's
approximate duals: every column whose reduced cost exceeds the dual tolerance 1e-7 in
absolute value is fixed at its value, every row whose dual exceeds it is fixed at its
activity, integer columns stay fixed. The face LP minimises a hashed generic objective (pair
duals pushed towards their finite bound, 1e-3 times a hashed weight on
every column; both constants) over those bounds. Its point is accepted only if it solved Optimal and its
node objective is at most `obj0 + 1e-6 (1 + |obj0|)`. Generic weights make ties on the face
unlikely but do not guarantee a unique minimiser. The point is unique only up to the face
identification (a reduced cost near the tolerance may put a column in or out of the face) and up to
the LP tolerances. The invariance check of A2 (an instrument since removed) measured what is achieved: it re-solved every
face LP cold, from a slack basis, and recorded the largest relative point difference and
objective difference between the warm and cold solves in the `[face-canon]` summary
(`BEERS_FACE_CANON_STATS=1`). Measured with it (A2, 2026-10-23): OR10x250-0.50_2.dat-50
2388 face LPs and OR10x500-0.50_6.dat-0 47, all accepted cold as well, largest relative
point difference 5.35e-12 and face-objective difference 1.16e-14 (native face LP:
1.61e-12 and 5.26e-14); the check left the trees unchanged. This measures agreement within
the identified face, not uniqueness.

**Writing one.** Register a factory with `ComplementarityBranchingPointRegistry::
registerStrategy(name, description, factory)` (same naming rules as policies; the built-ins
cannot be replaced) and select it by name. One instance exists per `HighsSearch`, alongside
the policy. A strategy's per-solve state belongs in `ctx.solve_state`, which every search of
the solve shares. The searches of the parallel tree (the default at `-j >= 2`) run
concurrently, so a strategy reads and writes that state only while holding
`ctx.solve_state.mutex`. The built-in `auto` takes its decision under it: the first search to
reach an eligible branching node decides (at `-j 1` and in the async tree's serial pre-phase
that node is fixed; between racing workers it depends on timing, like the async tree itself).
Statistics are the engine's: `outcome()` is informative only, and the face-LP counters are
tallied per node and summed per solve (`HighsMipSolverData::compl_branch_point_stats_`). `beers/check/TestComplementarityBranching.cpp` (`compl-branching-point-*`)
wraps the built-ins to check activation, the point the policy sees, and the fallbacks: a
wrong-size point, a non-finite point, a false "resolves every pair" claim and a failing
(unbounded) face LP.

## 8. Backlog

Carried over from the extension list of the former `architecture_flow.html`
(issue #106); not built or measured.

- **Pseudocosts for row pairs.** Row-active branches carry no pseudocost
  history: the `pseudocost` and `probe` rules score a row pair by max-product
  (`complBranchScorePseudocost` in `ComplementarityBranching.cpp`), and
  the pseudocost store is indexed by columns.
