# Complementarity branching policies

How to add a new rule for choosing **which complementarity pair to branch on**, worked
through on one example: *branch on the violated pair with the smallest index*.

The interface and registry live in
[`highs/mip/HighsComplementarityBranching.h`](../../mip/HighsComplementarityBranching.h);
its header comment is the reference, and this page is the walkthrough. Integer branching
is not affected: it is upstream HiGHS code, and pair branching only runs at a node where
no integer column was selected.

---

## 1. What a policy does, and what it does not

At a node where every integer is integral but some complementarity pairs are violated,
`HighsSearch::branch()` calls the **engine** (`HighsSearch::complementarityBranch`). The
engine:

1. runs λ-cleanup, which may prune the node or find an incumbent;
2. builds the list of **candidates**: every pair that fails the leaf test
   `min(|s|, |λ|) > feastol` *and* whose primal-side child would strictly tighten the
   local domain (flipping the pin side where only the other side tightens);
3. builds the list of **promoted** pairs: open pairs that root probing found valuable,
   plus a canonical response offer for the structural packing rule, only next to
   at least one candidate;
4. asks the **policy** to pick one entry from one of the two lists;
5. carries out the branch: sets the bound change, the sibling child (`λ := 0`) and the
   branching points the pseudocosts learn from.

The policy only does step 4. It returns an **index**, never a bound change. So it can't
create a child that changes nothing, can't drop a violated pair, and can't produce an
unsound disjunction. Those guarantees stay with the engine.

If the policy returns nothing usable (it abstains, or the index is out of range) while
candidates exist, the engine branches on the max-product candidate anyway. A broken
policy can make the search slow, but it can't make it wrong.

## 2. What a policy sees

`select()` receives a read-only `HighsComplBranchContext`:

| Field | Meaning |
|---|---|
| `candidates` | Violated, branchable pairs, in ascending `pair_index` order. Never empty when `select()` is called. |
| `promoted` | Probe-promoted open pairs, followed by an optional packing response. Usually empty. |
| `cleaned_dual` | λ-cleanup's canonical duals, indexed by `pair_index`; `nullptr` unless cleanup ran at this node. |
| `pseudocost` | This search's pseudocosts (`nullptr` in unit tests). |
| `localdom` | This search's local domain (`nullptr` in unit tests). |
| `depth` | Branching depth of the node. |
| `feastol` | The tolerance the candidate filter used. |
| `packing_price` | Read-only packing metadata: identity resource prices and verified positive scales for item duals. |
| `lp_solution` | This worker's current LP column values, when available. |

Recognized packing KKT models automatically select the registered
`packing-resource` policy when the named policy is empty and the integer
rule is the default. An explicit named `max-product` retains the ordinary
rule for comparison. Its resource-score signals are heuristic; the
engine still owns the disjunctions. See
[`packing_complementarity.md`](packing_complementarity.md).

Each `HighsComplBranchCandidate` carries:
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
#include "mip/HighsComplementarityBranching.h"

class SmallestIndexPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "smallest-index"; }

  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    HighsComplBranchSelection sel;  // empty = abstain
    for (size_t k = 0; k < ctx.candidates.size(); ++k) {
      const HighsInt pair = ctx.candidates[k].pair_index;
      if (sel.empty() || pair < ctx.candidates[(size_t)sel.index].pair_index) {
        sel.source = HighsComplBranchSelection::Source::kViolated;
        sel.index = (HighsInt)k;
        sel.score = -(double)pair;  // diagnostic only (HBS_BRANCH_TRACE)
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

This exact code is compiled and run by `check/bilevel/TestComplementarityBranching.cpp`
(between the `[doc-example-begin]` / `[doc-example-end]` markers, test case
`compl-branching-doc-example-smallest-index`). If you change one, change the other.

Notes on the example:
- **`score`** is only printed by `HBS_BRANCH_TRACE`; the engine never reads it.
- **No promotion.** The built-in rules end with `complBranchPromote(ctx, sel)`, which
  swaps a non-empty selection for the first promoted pair. A custom rule only promotes if
  it calls that stage itself. Add `complBranchPromote(ctx, sel);` before `return sel;` to
  get the built-ins' behaviour.
- **Reusable stages.** `complBranchArgmax` (with a scorer such as
  `complBranchScoreProduct`), `complBranchCleanupRerank` and `complBranchPromote` are
  public, so a rule can be "built-in X with a different scorer" in a few lines.
  `HighsComplBranchingScoredPolicy` composes them.
- **State.** A policy object may keep state (counters, per-pair history). One instance
  exists per `HighsSearch`, which means per worker and per heuristic dive. It is created
  on the first pair branch and discarded on every restart, because restarts re-presolve
  and renumber pairs. It is never shared between threads, so its own members need no
  locking.

## 4. Registering it

A rule becomes selectable once it is in the registry under a name. There are two ways.

### a) From application code (out of tree)

Link against `libhighs` and register before `Highs::run()`, with either the static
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

### b) As a built-in of the library (in tree, so `highs-bilevel` can use it)

The stock `highs-bilevel` binary only knows the rules compiled into it. To ship the rule,
add the class to `highs/mip/HighsComplementarityBranching.{h,cpp}` and one entry next to
the four existing ones in `registry()` in the .cpp:

```cpp
r->entries["smallest-index"] = {
    "branch on the violated pair with the smallest index",
    [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
             new SmallestIndexPolicy()); },
    /*seeds_pseudocost_from_probe=*/false};
```

Prefer this over a static registrar object inside the library: when `libhighs` is built
as a static library, the linker drops an object file that nothing references, and a
registrar in it would never run. The `registry()` table cannot be dropped.

Neither way touches `HighsSearch`.

## 5. Selecting it

```cpp
highs.setOptionValue("mip_complementarity_branching_policy", "smallest-index");
```

```bash
highs-bilevel -i model --highs-option mip_complementarity_branching_policy=smallest-index
```

- **Empty value (the default):** `mip_complementarity_branching_rule` (0–3) decides, as
  before.
- **Unknown name:** a warning at MIP set-up, once per solve, then the int rule is used.
- **Checking it took effect:** with `-V`, the `[config]` line prints the resolved
  `policy=`.

`seeds_pseudocost_from_probe` (the last argument of `registerPolicy`) asks the root
probe to warm-start the pseudocosts, as the built-in `probe` rule does. Only set it for
a rule that reads `ctx.pseudocost`.

## 6. Testing a new rule

- **Unit level.** Build a candidate list by hand, wrap it in a
  `HighsComplBranchContext`, call `select()` and check the index. The `colCand` and
  `rowCand` helpers in `TestComplementarityBranching.cpp` do this.
- **End to end.** Solve a small pair model with the rule selected and compare against an
  optimum enumerated over all pair sides (`enumerateOptimum` in the same file). A rule
  can change the tree, never the optimum.
- **Effect on the tree.** `check/bilevel/compl_branching_ab.sh <binary> <outdir>` runs
  the vendored benchmark instances for every built-in rule and writes one summary line
  per run (nodes, bounds, a hash of the decision trace). With `EXTRA_POLICY=1` it also
  runs each rule by name through `mip_complementarity_branching_policy`; add your rule's
  name to that loop (the `-b` flag only knows the four built-ins) to compare it against
  them. Run with `HBS_BRANCH_TRACE=1` to see every pair decision.


## 7. Resource-price spatial branching

The experimental [`packing_price_search`](packing_price_search.md) backend
branches on continuous follower resource prices and rebuilds product envelopes
inside each child interval. It has its own spatial search tree.
`ComplementarityBranchingPolicy::select()` only chooses an existing validated
complementarity pair; the engine supplies the two zero-side children. That
interface cannot express price interval children or their local envelope rows.
The backend consequently does not register a complementarity pair policy.
