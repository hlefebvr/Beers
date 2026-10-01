# Generalized (affine-expression) complementarity pairs — design

Status: DESIGN ONLY (2026-08-16). No code implements this yet. Everything cited
below was read from the tree at `e541ecf6f` (branch `bilevel`); line numbers are
against that state.

## 0. Why: the sorrell3 gap, quantified

Both solvers prove the same optimum on `sorrell3_0_100` (lp-lp, 1024 vars,
169,162 LL constraints, 170,186 complementarities). The difference is entirely
what presolve is allowed to do to the pairs:

| | CPLEX 22.1.2 (SOS1-KKT, reform off) | highs-bilevel (defaults) |
|---|---|---|
| complementarities eliminated | **170,186 / 170,186** (512 + 42,990 redundant-SOS + 126,684 by aggregation) | 43,502 (LL presolve; = CPLEX's redundant-SOS count exactly) |
| aggregator substitutions | **209,732** (3 passes) | 0 on pair members |
| solved model | 43,636 r × 44,148 c × 130,908 nz, **0 SOS — a pure LP** | 297,005 r × 253,880 c × 764,328 nz, **126,684 row pairs kept** |
| root LP | 0.06 s, 519 iters | **60.08 s, 66,174 iters** (95% of wall) |
| total | 9.4 s | 63.5 s |

Logs: `/home/tkleinert/repositories/bilevel-benchmarks/results/sos1kkt-v2-300/sorrell3_0_100.log`
(CPLEX) and `.../results/sweep2-defaults-300/sorrell3_0_100.log` (ours; the
Complementarity-presolve table shows `row pairs 126684 kept 126684`).

CPLEX can aggregate because its SOS1 objects are defined over *variables whose
recovery survives substitution*: an SOS over {s_i, lambda_i} stays meaningful
when lambda_i is rewritten as an affine expression. Our pairs are defined over
concrete column/row indices, so every member must be fenced off from exactly
the reductions that produce CPLEX's cascade. This document designs pairs over
affine expressions `a'x + b`, making substitution through stationarity
equalities legal.

## 1. Where we are: the concrete encoding and its protection contract

### 1.1 The two pair structs — the row pair is already the affine special case

- `HighsComplementarityPair` (`highs/lp_data/HighsLp.h:394-407`): column vs
  column, with `at_upper`/`bound_val` giving the primal side the semantics
  "residual of column `first` from a *reference bound*" — i.e. already a
  one-term affine expression `±(x_j − bound_val)`. `bound_val` is a frozen
  registration-time snapshot (`HighsLp.h:379-387`), which is why any linear
  transform of the member invalidates it.
- `HighsComplementarityRowPair` (`HighsLp.h:442-455`): **row residual vs
  column** — the primal side is already a full affine form `a'x` measured from
  a reference bound. Crucially, its contract (`HighsLp.h:424-437`) states that
  member *rows*, unlike member columns, "are legitimately REWRITTEN by
  presolve (substitution shifts, fixed-column removal, scaleMIP row scaling
  — including sense flips)"; HPresolve reads the reference bound live and
  re-syncs `bound_val` on exit, flipping `at_upper` across sign flips
  (`HPresolve.cpp:3239-3247`).

So the tree already contains, working end to end, an affine primal side: the
row pair. What no consumer supports anywhere is an affine **dual** side — the
consumer inventory (§3) found the `second` member to be a concrete continuous
column in every single reader, no exceptions.

### 1.2 The protection is two-layered

Layer A — **member protection** (what expression pairs remove):
- `colComplMember` / `rowComplMember` set at `HPresolve.cpp:222-260`;
  predicates `isComplMember`/`isComplRow` (`HPresolve.h:497-505`).
- Blocks: doubleton-equation substitution of a member (`HPresolve.cpp:3485-3495`),
  free-col substitution (`:3784`, aggregator site `:8653`), singleton-col
  removal (`:7955-7960`), implied-bound recording (`:2599`, `:2646` — this is
  what keeps `isImpliedFree(lambda)=false` and therefore members
  unsubstitutable, see `docs/todo.md` item 2d), implied-integer conversion
  (`:629`), scaling of bound-aware primals (`colBoundPairPrimal`,
  `:233-240`), parallel-column merge participation (`:3492`, detection skip
  near `:7362`), and use of a compl row as substitution pivot (`:290`,
  `:8653`).
- "Every follower variable, its bound slacks, and every constraint slack are
  complementarity members, so generic HiGHS presolve does not touch them"
  (`docs/presolve_paper_analysis.md`). On sorrell3 that is 126,684 protected
  rows plus their 169k+ protected dual columns.

Layer B — **global dual-reduction shutdown** (`hasComplementarity()`,
`HPresolve.h:507-516`): dominated columns (`HPresolve.cpp:1358`, `:4989`),
dual fixing/stuffing (`:5159`, `:5483`), dual-implied equations (`:488`,
`:571`, `:867`, `:3987`), non-equation substitution pivots (`:8653`). The
argument — the LP relaxation omits complementarity, so the LP optimum is not
the problem being solved — is independent of how pairs are encoded.
**Expression pairs do not touch layer B; it stays.**

What already works: pair *release* (`releaseResolvedComplementarityPairs`,
`HPresolve.cpp:6947-7142`) drops a pair once one side is pinned, rebuilds the
member flags and re-queues the released columns/rows so the generic cascade
can continue — the complementarity analogue of eliminating a redundant SOS1.
And both substitution sites already *allow* substitution through genuine
equalities for **non-members** (`docs/todo.md:169-174`). The one thing layer A
still forbids is eliminating a *member* — which is exactly the 209,732
substitutions CPLEX performs on sorrell3.

## 2. The generalized encoding

### 2.1 Semantics

A generalized pair is two *sides*, each an affine residual that is nonnegative
on the bilevel-feasible set, with the pair asserting the product is zero:

    side  := (expr, at_upper, bound_val)     residual r = at_upper ? bound_val − expr(x) : expr(x) − bound_val
    pair  := (side_a, side_b),   r_a · r_b = 0 at every feasible point

Today's column pair is (unit-column side, unit-column side); today's row pair
is (row-activity side, unit-column side).

### 2.2 Representation: carrier rows, not inline expression lists

Three candidate encodings were assessed:

**(i) Inline expression arena** — store `(index[], value[], constant)` per side
in `bilevel_` (CSR arena to survive 1.4M-pair scale). Rejected as the primary
encoding: presolve does not rewrite out-of-line lists when it transforms their
support columns, so every reduction site would need a splice hook plus a
col→pair incidence structure inside HPresolve; and every MIP consumer (all of
§3) would need bespoke expression evaluation, a new branching kind, and new
incremental activity tracking. This is the maximal-diff option.

**(ii) Exit-time affine map** — keep pairs concrete in the original space,
relax the member guards, and rebuild each side at the presolve boundary via
`HighsPostsolveStack::buildAffinePrimalMap` (`HighsPostsolveStack.cpp:1399-1659`),
the machinery `remapSdTemplate` already uses (`HighsMipSolverData.cpp:5930-5931`).
Assessment of reuse: the map is exactly right for what it does — it composes
`LinearTransform`, `FreeColSubstitution`, `DoubletonEquation`, `FixedCol`,
`SlackColSubstitution` transitively and poisons the piecewise recoveries
(`ForcingColumn`, `DuplicateColumn`; `HighsPostsolveStack.h:832-855`). But it
is the wrong *authority* for pairs, for two reasons. First, an unmappable SD
link may be dropped (dropping a cut is sound); an unmappable **pair may not**
— dropping a pair relaxes the model, which today's remap already does in its
defensive `zero_set_changed` path (`HighsMipSolverData.cpp:3103-3120`, with
the "final solve re-checks" caveat) and which expression pairs exist to make
unnecessary, not more frequent. Second, in-presolve consumers
(`complementarityBoundTighten`'s rules, release logic) would lose all
certificates for a substituted member mid-run, since the expression only
materializes at exit. Keep `buildAffinePrimalMap` for what it serves today;
do not put pairs on it.

**(iii) Carrier rows (RECOMMENDED)** — an expression side is a **model row**,
and the generalized pair is a pair of side references each of which is
row-or-column:

```cpp
// sketch; replaces both structs long-term, extends RowPair in increment 1
struct HighsComplementaritySide {
  bool is_row;       // false: column reference (today's `second`)
  HighsInt index;    // column or row, in the OWNING HighsLp's index space
  bool at_upper;     // side the residual is measured from
  double bound_val;  // reference bound; validity domain as HighsLp.h:424-437
};
struct HighsComplementarityExprPair { HighsComplementaritySide a, b; };
```

Rationale: this is the *already-proven* pattern, twice over. Row pairs
demonstrate that presolve maintains a member row correctly under every linear
transform it performs (rewrite-in-place, live reference bound, shrink remap at
`HPresolve.cpp:1282-1295`, side flip under scaling). The row-carried SD
template (`HighsLp.h:316-327`, protection at `HPresolve.cpp:261-281`)
demonstrates the same for rows kept *only* as carriers of a linear form
("Column substitutions still REWRITE these rows — that is presolve
transforming the carried linear form for us"). Under (iii) the aggregation
cascade beyond the first step comes for free: once the dual member is a row,
later substitutions of its (unprotected) support columns rewrite the carrier
in place through the ordinary machinery, with presolve's existing fill-in
control — no expression-splicing code at all.

### 2.3 How a member substitution produces a carrier row

Stationarity rows are equalities `a_i·lambda_i + sum_k c_k z_k = rhs`. To
eliminate member `lambda_i` (bounds `[0, ub]`):

1. Use the row to eliminate `lambda_i` from every *other* row and the
   objective (the standard `substitute()` elimination loop,
   `HPresolve.cpp:3257` ff).
2. **Keep the pivot row** instead of deleting it, with `lambda_i` removed and
   `lambda_i`'s bounds transferred onto it: for `a_i > 0` the row becomes
   `sum_k c_k z_k ∈ [rhs − a_i·ub, rhs]` — a **ranged row** whose upper-bound
   residual is `a_i·lambda_i`. Mark it `rowComplMember`-protected (never a
   pivot, never redundant-deleted while its pair lives).
3. Repoint the pair: `(primal_side, {is_row=false, lambda_i, ·, 0})` becomes
   `(primal_side, {is_row=true, R, at_upper=(a_i>0), bound_val=rhs})`.
   Zero sets coincide exactly: `lambda_i = 0 ⇔ activity(R) = rhs`, and the
   residual is the positive scale `|a_i|·lambda_i`, so positivity certificates
   transfer too. `a_i < 0` mirrors to the lower side — the same sign-flip
   handling `scaleStoredRow` already performs for member rows
   (`HPresolve.cpp:3239-3247`).
4. Postsolve: record the substitution as today (recovery
   `lambda_i = (rhs − sum c_k z_k)/a_i` is the existing
   `FreeColSubstitution`/`DoubletonEquation` undo shape). Note HiGHS today has
   no "substitute a bounded column, keep the pivot as a ranged row" primitive
   — free-col substitution requires implied-freeness and deletes the row;
   doubletons transfer bounds onto the stay *column*. This keep-the-row
   variant is the main new presolve mechanism (it is what CPLEX's aggregator
   does). Implied-freeness of `lambda_i` (provable with the C2 scratch FBBT
   certificates, `HPresolve.cpp:6601-6620` — a primal argument, hence sound)
   only makes the transferred bounds redundant; keep the carrier row anyway,
   it is the pair's value carrier.

Net model-size effect per substitution: −1 column, rows conserved. Rows drop
below that only via later reductions on the carrier (e.g. its bounds proved
redundant *and* its pair resolved). That is weaker than CPLEX's −44,015 rows
on sorrell3, and is the honest expectation for increment 1; the census in §5
step 0 measures how much of the row-side gap multi-step composition recovers.

### 2.4 Index-space contract

- **In presolve**: both sides live in the current (shrinking) space, maintained
  exactly as row pairs are today: index compression at every `shrinkProblem`
  (`HPresolve.cpp:1262-1295` — extend the row-pair branch to remap a row-typed
  dual side through `newRowIndex`), live reference bounds, side flips under
  scaling.
- **At the MIP boundary**: `remapComplementarityPairs`
  (`HighsMipSolverData.cpp:3052-3270`) currently rebuilds *everything* from
  the immutable original pairs via cumulative index inverses
  (`buildPresolvedColMap`, `getOrigRowsIndex`) — the right rule when nothing
  is ever repointed (raw-index contract, bug class 2: never remap from
  `presolvedModel`, the stack is cumulative). A repointed pair breaks that
  rule's premise: its original dual column no longer maps
  (`presolved_of[lambda] = −1`), and the rebuild would count it
  `col_dual_removed` and silently drop it — an unsound relaxation. The
  authority for repointed pairs must therefore be the **in-presolve pair
  vector**, following the row-carried SD template's precedent exactly
  ("maintained INSIDE presolve ... Validate only; do NOT rebuild from src",
  `HighsMipSolverData.cpp:5864-5891`, cumulative across restarts). Concretely:
  keep rebuild-from-original for pairs presolve never repointed; switch the
  row-pair channel's authority to the presolve-maintained vector plus a
  validation pass (index ranges, side re-derivation from the presolved row as
  the remap already does at `:3197-3223`). The restart move-out/move-back of
  the pair vectors (`HighsMipSolverData.cpp:4087-4106`) then composes for the
  same reason the row-carried template does.
- **Original space is never touched**: `orig_model_->bilevel_` keeps the
  concrete original pairs, so the final-solution cross-check
  (`HighsMipSolver.cpp:1887-1975`) and `solutionFeasible` on original-space
  MIP starts keep their current semantics unchanged.

## 3. Consumers: what must change, and how

The inventory below is exhaustive for readers of `bilevel_.pairs` /
`bilevel_.row_pairs`. The recurring pattern: everything that today handles a
**row-typed primal side** generalizes mechanically to a row-typed dual side;
the sites that hard-require a dual *column* are enumerated per consumer.

### 3.1 HighsDomain pair branching

Mechanism today: branching picks the best violated pair
(`HighsSearch.cpp:1640-1849`) via `complementarityPairValue` clamped to the
local domain; the first child is the **primal-tight** pin — a column bound
change `{col_boundval, best_s, col_boundtype}` for column pairs
(`:1838-1848`), or a **row-active** change `{row_boundval, best_row,
row_boundtype, isRow=true}` for row pairs (`:1828-1836`). The second child
always fixes the sibling dual column: `{0.0, compl_sibling_col, kUpper}` with
an explicit "the dual side is always a column bound change" comment
(`HighsSearch.cpp:1999-2010`, likewise `:2149-2160`, `:2325-2338`).

"Force an expression to its bound" is therefore already answered by the tree:
it is a **node-local row-bound change**. `HighsDomainChange.isRow` routes
`changeBound` to `changeRowBound`/`doChangeRowBound`
(`HighsDomain.cpp:2136-2139`, `:2036`), which mirror the column path with
`rowLowerPos_`/`rowUpperPos_` stack positions and node-local
`row_lower_`/`row_upper_` that are flushed to the LP relaxation alongside
column bounds (`HighsDomain.h:305-308`, `:470-474`). Pinning a dual carrier
row to zero residual = one row-bound change moving the far bound onto
`bound_val` (for §2.3's `a_i>0` case: `row_lower := rhs`) — identical in kind
to the row-active child that exists.

Changes needed:
- The second-child path must lose its column-only assumption: emit a
  row-flavoured sibling change when the dual side is a row
  (`HighsSearch.cpp:2001-2007` and its two siblings).
- Pseudocost branching (rules 1/2) has no row support — `use_pseudocost &&
  !pairval.is_row` (`HighsSearch.cpp:1725`); row-typed dual sides fall back to
  the product/maxmin scores exactly as row-typed primal sides do today. A
  pseudocost story for rows is future work, not a blocker.
- Known, accepted degradations that row branches already carry and expression
  pairs multiply: conflict analysis is skipped whenever a row change is on
  the stack (`stackHasRowChange`, `HighsDomain.h:370-381` — row literals have
  no column-literal representation; note `HighsConflictPool.cpp:24` records
  that `HighsRedcostFixing` lacks even the guard); orbital fixing refuses row
  branches (`HighsSearch.cpp:70-72`); DebugSol goes blind
  (`HighsDebugSol.cpp:167-171` early-out on `isRow`, `:283-288` prune checks
  disabled once a row change is on the stack). These are the *cost side* of
  the design and belong in every measurement of §5.

### 3.2 HighsDomain propagation and the cost model

`propagateComplementarity` (`HighsDomain.cpp:2919-3168`, invoked from the
propagation loop at `:2716`/`:2723`) is the node-level analogue of
`complementarityBoundTighten`:

- **Column pairs** (mask 1): rules r1 (residual provably positive ⇒
  `lam.ub := 0`) and r2 (`lam.lb > feastol` ⇒ pin s at its reference bound),
  reading only the four member bounds (`:2971-3013`). Scale: Θ(#pairs) per
  round was the 1.43M-pair problem on supportcase19_0_100, solved by the
  dirty-set CSR adjacency `ComplPairAdjacency` (`HighsDomain.h:391-467`):
  `doChangeBound` marks incident pairs, sweeps are bit-identical to the full
  pass (full-scan / dense-flag / min-heap incremental regimes at
  `:3015-3082`). O(#changed cols) per flush instead of O(#pairs), same
  machinery protecting pair columns from the continuous-column filter in
  `flushDomainChanges` (`HighsDomain.h:635-654`).
- **Row pairs** (masks 2/4): full loop over `row_pairs` (`:3085-3165`) using
  the incrementally maintained activity bounds (`getMaxActivity`/
  `getMinActivity` over `activitymin_`/`activitymax_`), with two hardening
  contracts that must carry over verbatim to any new rule: the scale-aware
  certificate margin (10× row inf-norm × feastol, reusing precomputed
  `maxAbsRowCoef`, `:3106-3136`) and the dynamism refusal
  (`HIGHS_COMPL_PROP_DYN`, default 1e8, `:3120-3134`). Mask 7 (all three
  rules) measurably churns and is not recommended (`:2931-2937`,
  `docs/propagation_hardening.md`).

For a row-typed dual side the rules generalize symmetrically, with activity
bounds replacing column bounds: primal residual provably positive ⇒ pin the
dual carrier active at its zero-side bound (row-bound change, was
`lam.ub := 0`); dual carrier's residual provably positive (its activity
provably off `bound_val` by the scale-aware margin) ⇒ pin the primal side.
Certificates stay interval arithmetic over committed local bounds — sound in
any subdomain, as the header comment argues (`:2925-2930`).

Cost model vs today: each expression side adds one row to the standard
incremental activity tracking (per bound change of a support column:
O(1) amortized activity update, which `updateActivityLbChange`/`UbChange`
already pay for every model row). The genuine scaling risk is not the
activity updates but the **unfiltered row-pair loop**: fine at today's counts
(132 row pairs vs 1.43M column pairs on supportcase19, `HighsDomain.h:409-412`)
but Θ(126,684) per propagation round on sorrell3-class models the moment those
pairs start being branched on rather than dying at the root. Required work
item: extend dirty-set filtering to row-typed sides, marking a pair dirty
from the activity-update walk (the natural hook: `updateActivityLbChange`
already visits exactly the incident rows) — the same idempotence argument as
`ComplPairAdjacency` applies since the row rules also fire off monotone
certificates. Same issue in the branching candidate loop:
`complementarityPairValue` is evaluated for **all** pairs per branching call
(`HighsSearch.cpp:1680-1687`); it must read the domain's incremental
activities rather than rescanning `ARstart_/ARvalue_` per pair.

### 3.3 The complementarity probe

`probePass` (`HighsMipSolverData.cpp:1714` ff) evaluates pair sides by
temporarily applying `HighsDomainChange`s: the column loop builds
`s_pin = {bv, s, kLower/kUpper}` and `evalSide({0.0, lam, kUpper})`
(`:2131-2200`); the **row loop already builds row pins**
`{bv, row, kLower/kUpper, isRow=true}` (`:2214-2260`), gated by
`allow_row_pins` (mode bit 1, `:2211`). A row-typed dual side needs its pin
emitted as a row change — the same mechanical change as branching's second
child; `evalSide` is agnostic once the change is well-formed.

Sites that hard-require a dual *column* and should simply **skip repointed
pairs** in increment 1 (declining a valid tightening is always sound):
- `complementarityRedcostTighten` (`:1000-1050`) and `applyRootRedcostCaps`
  (`:1162-1190`) index `redcost[col]`/`complrootredcost[col]`. A row-side
  analogue would read the row dual — possible, separate work item, not
  required for soundness.
- The `probe_is_lambda[p.second]` block classifier (`:1786-1794`) and probe
  ordering by root values (`:1260-1283`) — skip or key on the carrier row.

### 3.4 Lambda cleanup

`HighsLambdaCleanup.cpp` floats the dual columns of violated pairs in an
auxiliary LP (float set seeded from `pairs[i].second`/`row_pairs[i].second`,
`:104-114`; primal members excluded — column pairs via `excluded[p.first]`
(`:69-70`), row pairs by excluding the *entire row support* (`:71-81`), which
is precisely the pattern a carrier row needs on the dual side too.

But note the substance, not just the mechanics: cleanup floats duals **with
the primal point fixed**. A substituted dual has no freedom left — its value
is the affine function of the (fixed) primal point; there is nothing to
float. Repointed pairs therefore drop out of cleanup *semantically*, not just
mechanically: exclude their carrier support from the float set and neither
seed nor score them. Cleanup keeps operating on the surviving concrete-dual
pairs. Since cleanup's measured value is tree-shaping on pair *branching*
(`docs/lambda_cleanup.md`: 328 vs 320 solved, −63% nodes), and substitution
removes exactly those pairs from the branching population, this is coherent —
but it must be measured (§5), because it means the cascade trades away some of
cleanup's win.

### 3.5 Separators reading pairs

`HighsComplementarityCuts.cpp` (intersection cuts) is the strongest
concrete-index consumer: each side of a `ViolatedPair` needs a **simplex
tableau row** — `col_to_basis_row_[col]` for column sides (`:1497-1519`),
`row_to_basis_row_[row]` for row sides (the logical's tableau row,
`:1531-1556`, skipping basic-logical-less rows). A carrier row therefore
plugs into the *existing* row path; the dual side switches lookup exactly as
the primal side did. A free-floating inline expression (encoding (i)) would
have had no tableau row at all — a further argument for carrier rows.

Registration side effects to keep in mind: pair presence swaps the separator
roster wholesale (`HighsSeparation.cpp:48-70`: tableau/path/mod-k off,
complementarity cuts on) and keys the separation loop on
`hasViolatedComplementarityPair` — presence predicates are untouched by this
design since repointed pairs stay in the vectors.

`sd_template.pair_links` are a different structure (bilinear slicing, one
link per C nonzero, `HighsLp.h:338-351`), but their remap is the tree's
precedent for affine multiplier survival: `u_col` may come back from
`buildAffinePrimalMap` as `u_scale·z + u_shift` and the link carries that
(`HighsMipSolverData.cpp:6125-6162`; whole-channel disable if any `u` goes
multi-term or poisoned). Under the carrier-row design the pair channel's
`u_col` for a repointed pair would need the same treatment or a skip.

### 3.6 remapComplementarityPairs

Covered in §2.4. Summary of the concrete change: keep the column-pair path
(rebuild-from-original, zero-set and bound-aware defences at
`HighsMipSolverData.cpp:3103-3120`) as is; change the row-pair channel's
authority to the presolve-maintained vector with validate-and-re-derive
(side metadata re-derivation already exists at `:3197-3223`). Two existing
limitations become load-bearing and must be finished first:
- **Ranged rows**: the re-derivation *drops* a ranged survivor
  (`:3215-3220`, "documented unreachable today") and the struct docs specify
  ranged rows carry two pairs with per-pair sides (`HighsLp.h:409-422`).
  Bound-transfer carrier rows are ranged by construction, so ranged-row pair
  support goes from dead code to prerequisite.
- The drop-on-unmappable escape hatches must become hard refusals for
  repointed pairs (raw-index contract rule 3: decide whether dropping is
  sound *before* designing the fallback — for pairs it is not).

### 3.7 Presolve release/commit logic

`releaseResolvedComplementarityPairs` (`HPresolve.cpp:6947-7017`) and
`dropResolvedComplementarityPairs` (`:7019-7142`) generalize side-wise:

- "side fixed at zero" for a row side = row pinned active at the pair's
  reference bound — exactly the `residual_zero` test the row-pair drop
  already performs against live bounds (`:7056-7069`).
- "side provably positive ⇒ pin the partner" — the row-pair release loop
  (`:6984-7012`) already implements pin-the-row-active; the mirror rule
  (primal positive ⇒ pin dual carrier active at its zero side) is the row
  version of `changeColUpper(lam, 0)` (`:6968-6969`).
- `complColFixValue` (`HPresolve.h:136-142`) records members that leave at a
  fix value; a member that leaves by **substitution** has no entry, and the
  existing certificate helpers (`complSideFixedAtZero`/`complSidePositive`,
  `:6895-6911`) then return false for it — i.e. the pair is conservatively
  retained, which is correct, and with the repoint it is retained *with a
  live side* instead of a dead index. The `removeRow` deletion-verdict
  recording (`complRowDeletedResolved`, `:8825-8840`) extends to carrier
  rows unchanged (they are `rowComplMember`).
- Member-flag rebuild after a release (`:7100-7128`) must set
  `rowComplMember` for row-typed dual sides so a resolved pair releases its
  carrier row to ordinary reductions — the cascade's second wind, same as
  today's column release.

### 3.8 The long tail

- **Incumbent gate**: `solutionFeasible` evaluates row-pair residuals from
  row activities already (`HighsMipSolver.cpp:2382-2417`); a row-typed dual
  side is the same evaluation. This gate covers every incumbent source
  including MIP starts.
- **Fixed-model final LP** (`HighsMipSolverData.cpp:3759-3813`): pins the
  victim side; the row-pin path exists (`:3783-3800`), the dual-side pin
  gains a row case.
- **Heuristics**: all primal heuristics are disabled wholesale under pairs
  (`HighsPrimalHeuristics.cpp:39-42`, `HighsFeasibilityJump.cpp:14-17`), so
  nothing to do there. The wrapper-side rounding/PADM heuristics consume
  the *wrapper's own original-space* lists (`kkt_heuristics.hpp:423-426`,
  `bilevel_rounding.hpp:69-76`), which this design leaves untouched
  (§2.4).
- **Restart**: pure pair models never take the stock restart triggers
  (`restartAllowed`); since 2026-10-01 they restart only via the serial-tree
  incumbent trigger (`pairIncumbentRestartDue`), which rebuilds through the
  same move-out/move-back path, so the note below applies to it too; for
  mixed models the pair/template move-out/move-back (`:4087-4118`) must carry
  the extended struct, and `percentageInactiveIntegers`' resolved-pair test
  (`:3990-4030`) gains the row-typed dual case.
- **DebugSol / conflicts**: already degraded for row branches (§3.1); no new
  mechanism, but the blast radius grows with every repointed pair. A cheap
  partial mitigation for DebugSol: evaluate carrier-row activity against the
  debug solution instead of early-outing — worth doing, not blocking.

## 4. The presolve unlock: what becomes legal, what stays illegal

**Legal, with soundness arguments:**

1. **Substitution of a member through a genuine equality row** (free-col
   substitution and the aggregator path, guards at `HPresolve.cpp:3784`,
   `:8653`; doubleton special case at `:3485-3495`). Argument: exact Gaussian
   elimination is a bijection of feasible sets; the pair predicate
   `r_a(x)·r_b(x) = 0` is a pointwise statement; the substituted side's
   residual reappears as a positive scaling `|a_i|·lambda_i` of the carrier
   row's residual (§2.3), so zero sets and strict positivity — the only two
   facts any pair rule ever uses — are preserved exactly. Equality is
   required: under complementarity a *non*-equation pivot rests on
   dual-implied row bounds, a layer-B dual argument (comment at
   `:8655-8658`) — unchanged.
2. **Doubleton aggregation of a member** — special case of 1 with the stay
   column's bounds handling replaced by the carrier-row bound transfer.
3. **Linear transforms (scaling/shifting) of a member** — currently blocked
   for bound-aware primals (`colBoundPairPrimal`, `:233-240`) and via the
   implied-integer shift guard (`:625-629`), with `origColTransformed` as the
   remap's last-line defence (`HighsMipSolverData.cpp:3108-3120`). For a
   row-carried side these are already legal today (the row-pair contract);
   generalizing the primal column side to a carrier row inherits that
   legality. The zero-set/`origColTransformed` drop-defences then protect a
   shrinking set of pairs instead of relaxing the model.
4. **Parallel-column merges among *support* columns of a carrier row** —
   legal with no new code: a duplicate merge preserves every row's activity
   (the merged column carries the summed contribution), and under the
   carrier-row design pair soundness depends only on row activities. The
   piecewise-recovery poison (`AffinePrimalMap` flags both merge members,
   `HighsPostsolveStack.cpp:1643-1648`; the separation-model incident in
   `docs/separation_model_presolve.md`) is a *recovery* problem, which pairs
   under encoding (iii) never perform. Today these merges are blocked
   whenever a member is involved (`:3492`, `:7362`); after repointing there
   is no column member to block.

**Stays illegal, with reasons:**

- **All layer-B dual reductions** (dominated/forcing columns, dual fixing,
  stuffing, dual-implied equations, non-equation substitution pivots). The
  LP-relaxation-vs-true-problem argument is orthogonal to pair encoding.
  This also caps the expectation: CPLEX's aggregator runs *with* its
  SOS-restricted dual reductions off too, so parity on substitutions does
  not require touching this — but any CPLEX reduction that is dual in nature
  remains out of reach.
- **Duplicate-column merge and ForcingColumn on a pair member itself** (a
  concrete-column side): recovery is piecewise, the member's zero set is not
  a linear image of the survivor's — the existing guards stay for sides not
  yet repointed.
- **Substituting *through* a complementarity/carrier row** (pivot =
  `isComplRow`): the pivot row is deleted by substitution, destroying the
  residual carrier of a live pair. `docs/todo.md:55-63` already questions
  whether this guard is broader than necessary; under this design the sound
  relaxation would be "legal iff the row's pair is simultaneously repointed
  to the rearranged row", which is increment-4 material at best. Keep the
  guard.
- **Deleting an unresolved carrier row** — same rule row pairs live by today
  (`rowComplDual` gate; warning path at `:7076-7083` documents the unsound
  case that this design must keep unreachable).
- **Dropping a pair that fails to map** — never sound; refusals must fall
  back to protection (do-not-substitute), not to dropping.

## 5. Migration path

Guiding constraints: the fork's dominant historic bug class is silent
index-space corruption — `docs/presolve_raw_index_contract.md` records
thirteen distinct classes, including the cumulative-stack double-remap (its
§bug 2), the `obj_ratio` field-omission (bug 5) and its inverse
copy-then-overwrite trap (bug 6), assert-only invariants compiled out of
benchmark builds (bug 4), and the weak-oracle lesson (bug 12: a mutation
sweep that cannot produce a wrong answer proves nothing — calibrate the
oracle). Every step below ships with its oracle.

**Step 0 — measure before building (no behavior change).**
(a) Census instrumentation in HPresolve: for each member dual, is its
stationarity row a genuine equality with pivot `rowsize ≤ k+1`, and is the
member implied-free under C2 scratch bounds? Report one-step-substitutable
counts per instance across the 434-corpus and the sorrell3 family.
(b) **Barrier-root experiment**: the docs contain *no* recorded attempt at a
barrier root LP (only `HBS_PADM_IPM`, measured slower for PADM sub-LPs,
`docs/solver_options.md:49`); sorrell3's entire deficit is one 60 s simplex
solve of a 340 k-row LP. One env-gated run of the root LP with
`solver=ipm` on the sorrell3 family is a day of work and directly bounds
this feature's headline payoff. Run both before writing any presolve code.

**Step 1 — smallest sound increment (default-off `HBS_EXPR_PAIRS=1`).**
Dual-side one-step substitution only: member lambda of a **row pair**,
through one genuine equality with support cap `k` (pivot rowsize), producing
a protected ranged carrier row and a repointed pair (§2.3); prerequisite
sub-items: ranged-row pair completion (§3.6), remap authority switch (§2.4),
release-logic side generalization (§3.7), and the minimal MIP-side set —
propagation dual-row rules, branching sibling row child, probe row pin,
incumbent gate, fixed-model pin (§3.1–3.3, 3.8). Cuts may simply skip
repointed pairs at first (sound). Column pairs untouched; the 1.43M-pair
CSR fast path is not disturbed.
Measure: pairs repointed; presolved model size; root LP time/iters; wall;
tree size; solved count on the full corpus per
`docs/perf_benchmarking_playbook.md` (pinned binary, deterministic mode);
lambda-cleanup delta (§3.4). Validate: SOS1-KKT reference optima +
`solutionFeasible` cross-check (already always-on), plus a **calibrated**
mutation oracle in the new remap path (rotate the carrier-row index
post-validation; first *prove* the rotation changes an answer on a known
instance, per bug class 12).

**Step 2 — let the cascade run.** Allow further substitutions to rewrite
carrier rows in place (free today for non-member support; verify fill-in
limits bound carrier growth) and allow support-column parallel merges (§4.4).
Extend dirty-set propagation filtering to row-typed sides and make the
branching candidate loop read incremental activities (§3.2) — gate corpus
defaults on these landing.

**Step 3 — primal column side.** Generalize the column-pair primal member
(bound pairs `(y_j, mu_j)`) the same way; this is where the xuLarge-class
bound-pair instances (1.43M pairs) enter, so it rides on step 2's filtering.

**Step 4 — optional strength work**: row-dual redcost analogues (§3.3),
carrier-aware DebugSol (§3.8), pseudocosts for row branches, relaxing the
compl-row-pivot guard under simultaneous repointing (§4).

**Expected payoff, honestly bounded.** sorrell3-class: CPLEX's 209,732
substitutions turn a 60 s root grind into a 0.06 s LP; step 1 alone removes
one column per substitutable pair and conserves rows, so the realistic step-1
outcome is "materially smaller root LP, not CPLEX parity" — the census (step
0a) decides whether the remaining gap is worth steps 2–3 (the barrier
experiment 0b informs the root-time symptom only; see the NB in the
do-not-build section). Elsewhere: the corpus-wide prior says pair-member protection
is *not* the binding constraint on most families (`docs/ll_presolve_spec.md`
sweep yields: tree/rndgraph/K/interdiction "clean zero"; the
where-CPLEX-wins analysis attributes the deficit to per-node LP overhead,
not root LP size), so the corpus expectation for step 1 is
neutral-to-slightly-positive with the win concentrated in
sorrell3/supportcase19-shaped models.

**Risks, ranked.**
1. Index-space corruption (13 documented classes; the remap authority switch
   is exactly the kind of change bug class 2 punishes). Mitigation: carrier
   rows keep everything in-model (no cross-boundary lists), refuse-don't-drop,
   inline round-trip checks (never assert-only), calibrated mutation oracle.
2. Silent relaxation via pair dropping on any failure path (the current
   remap already has two such paths; they must become refusals for repointed
   pairs).
3. Ranged-row semantics (three historically inconsistent per-site
   conventions, `HighsLp.h:412-415`; the drop-ranged-survivor branch is live
   code today).
4. Propagation/branching hangs and churn — the no-op-branch hang and the
   scale-margin incidents are documented (`docs/propagation_hardening.md`);
   every new rule must keep the no-op guard (`HighsSearch.cpp:1692-1722`),
   the scale-aware margins and the dynamism refusal.
5. Search-quality regression from more row branches: no conflicts, no
   redcost fixing guard (`HighsConflictPool.cpp:24`), no pseudocosts, blind
   DebugSol — the tree may grow even as the LP shrinks.
6. Numerics: carrier rows accumulate substitution fill-in and coefficient
   spread; the 1e8 dynamism gate will start refusing certificates — count
   refusals in step-1 telemetry.
7. Throughput: Θ(#row_pairs) loops (propagation, branching candidates,
   probe) become the bottleneck the moment repointed pairs survive to the
   tree; step 2's filtering is not optional at sorrell3 scale.

## 6. Honest counter-case: when not to build this

The pragmatic alternatives and what they cover:

- **Barrier root LP.** Untested (no doc records it) and squarely aimed at
  the sorrell3 symptom: one huge, hard *simplex* root solve on a model that
  branches little or not at all (sorrell3: 1 node). Even if step 0b shows
  barrier + crossover solving the 340 k-row root in seconds, that covers the
  root-time SYMPTOM only: presolve aggregation would still shrink every node
  LP, propagation pass, and the memory footprint on every instance where
  protection binds — a broad structural payoff barrier cannot provide
  (decided 2026-08-16: barrier does not gate this design). Context: the
  node-LP-profile memory says the per-node fixed cost, not size, dominates
  there. This is the cheapest possible falsifier and must run first.
- **Facet/coverage gating and -R box bounds** (`docs/solver_options.md:18`:
  the coverage gate already skips vacuous SD blocks on 154/434;
  `r-boxbounds` memory): these attack separation setup cost, not pair-count
  LP bloat — complementary, not overlapping.
- **Two-phase wrapper aggregation**: run the substitution cascade in the
  wrapper (which owns the KKT reformulation) before publishing. This is
  *not* an alternative to the encoding — the published pairs would still
  need expression/carrier sides — only an alternative *location* for the
  transformation, and an inferior one: it forfeits interleaving with the
  generic reductions (the release-cascade feedback loop of
  `fastPresolveLoop`), forfeits restart-round re-application, and duplicates
  presolve infrastructure the fork already owns. The wrapper's LL presolve
  already matches CPLEX's redundant-SOS phase exactly (43,502 = 512+42,990 on
  sorrell3); the remaining 126,684 are precisely the aggregator's share.
- **Do nothing**: hb already leads the corpus baseline (317 vs 286 solved,
  `docs/perf_benchmarking_playbook.md`), and CPLEX's win rests on more than
  aggregation (node throughput, dual reductions we must keep off).

**Evidence that would justify NOT building expression pairs:**
1. Step 0a: the one-step-substitutable census is small CORPUS-WIDE — this is
   the decisive test. The motivation is NOT limited to the 2-3 recorded loss
   instances: aggregation shrinks the model for the whole tree on every
   instance where member protection blocks reductions, so the census
   quantifies the broad payoff, not just the sorrell3 family.
2. Corpus telemetry shows the protected-pair share of presolved model size
   is small on most instances (consistent with the where-CPLEX-wins
   analysis, which points at per-node overhead).
NB the barrier-root experiment (step 0b) is an INDEPENDENT lever for
root-LP-time symptoms (neos-873061-class), not a gate on this design: even
a barrier that saves sorrell3's root would leave every node LP, propagation
pass, and memory footprint carrying the un-aggregated model. Do not treat
"barrier fixes the observed losses" as evidence against building this
(decided 2026-08-16).
If both census tests come back small, file this design as the documented
answer to "why don't we just do what CPLEX does" and spend the effort on
node-LP overhead instead. Otherwise step 1 is the smallest sound path to
the aggregator cascade, and everything it needs that is genuinely new
(bounded-column substitution keeping a ranged carrier row; ranged-row
pairs; remap authority for repointed pairs) is enumerated above with its
owner site.
