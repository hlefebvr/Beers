# Presolve for the HiGHS LP-LP bilevel solver

### Carrying over, strengthening, and extending Kleinert, Manns, Schmidt & Weninger (2021)

**Paper.** *Presolving Linear Bilevel Optimization Problems*, T. Kleinert, J. Manns, M. Schmidt,
D. Weninger. EURO Journal on Computational Optimization 9 (2021) 100020.
Preprint: <https://optimization-online.org/2021/03/8286/> ·
Journal: <https://www.sciencedirect.com/science/article/pii/S2192440621001477>

**Scope of this document.** This analysis targets **only** the HiGHS-submodule LP-LP complementarity
solver: the KKT reformulation built in `incl/highs_bilevel/` + `incl/util/model_builder.hpp`, solved
by the native HiGHS complementarity branch-and-bound with Balas intersection cuts (see
`docs/intersection_cuts.md`). It deliberately ignores the other bilevel backends in the repository.

**Companion doc.** Read alongside `docs/intersection_cuts.md`, which describes the cut machinery this
report proposes to strengthen (see §5, E3).

---

## Table of contents

1. [Executive summary](#1-executive-summary)
2. [Notation and the two layers of presolve](#2-notation-and-the-two-layers-of-presolve)
3. [The central caution: bilevel presolve is not single-level presolve](#3-the-central-caution)
4. [Carry-over: paper techniques mapped to our solver](#4-carry-over-paper-techniques-mapped-to-our-solver)
5. [Extensions and genuinely new techniques](#5-extensions-and-genuinely-new-techniques)
6. [Implementation roadmap](#6-implementation-roadmap)
7. [Implementation architecture: lower-level presolve](#7-implementation-architecture-lower-level-presolve)
8. [Safety checklist](#8-safety-checklist)
9. [Theorem reference (as stated in the paper)](#9-theorem-reference)

---

## 1. Executive summary

**Question 1 — can we carry techniques over?** Yes. Several of the paper's methods map cleanly onto
our KKT/complementarity solver. The two with the highest payoff — **duality fixing** (Thm 2) and
**bound moving** (Obs. 1 / §3.1) — are exactly the ones that reduce the number of complementarity
pairs, which is the quantity that governs our branch-and-bound cost. Neither is currently done at the
bilevel-model level. Duality fixing is nearly free to implement.

**Question 2 — can we strengthen / extend / invent?** Yes, and this is where our solver can go *past*
the 2021 paper. The paper predates the complementarity-B&B-with-intersection-cuts machinery now living
in our HiGHS fork. That machinery is the lever for several new techniques with no analogue in the
paper — notably **complementarity implication/conflict probing** (E2) and **dual OBBT to obtain finite
λ bounds that unlock strengthened intersection cuts** (E3).

**The one reframing to keep in mind.** The paper measures presolve in the single-level currency of
*rows and columns removed*. Our solver's search is a branch-and-bound over `k` complementarity pairs
with worst-case cost `~2^k`. So for us the right currency is **complementarity pairs removed, `Δk`**.
Every technique below is judged by that yardstick.

---

## 2. Notation and the two layers of presolve

### 2.1 The linear bilevel problem

Following the paper (adapting constraint senses to our code where noted):

$$
\min_{x,y}\; c^\top x + d^\top y
\quad\text{s.t.}\quad (x,y)\in\Omega,\;\; y \in S(x),
\tag{1}
$$

where the **shared/high-point feasible set** is
$\Omega = \{(x,y): A x + B y \ge a,\; C x + D y \le b\}$ (upper-level rows `Ax+By≥a`, lower-level rows
`Cx+Dy≤b`), and the **follower's rational reaction set** is

$$
S(x) = \arg\min_{y}\{\, f^\top y : C x + D y \le b,\; \underline{y}\le y\le\overline{y}\,\},
$$

with follower objective vector `f` (called `dl` in our code, see `Instance_Data`). The **optimal-value
function** is $\varphi(x)=\min_y\{f^\top y : Cx+Dy\le b,\ \underline y\le y\le\overline y\}$.

> **Convention note (implementation trap).** The paper writes lower-level rows as `Dy ≥ b − Cx`.
> Our `Instance_Data` stores them as `Cx + Dy ≤ b`. Every sign test taken from the paper (duality
> fixing, dominated columns) **must be flipped** to our `≤` convention. The correct signs for our code
> are given explicitly in §4.1.

- **High-Point Relaxation (HPR):** $\min\{c^\top x+d^\top y:(x,y)\in\Omega\}$ — drops follower
  optimality. A lower bound; **not** a safe basis for presolve (see §3).
- **Value-function reformulation (Problem 4 in the paper):**
  $\min\{c^\top x+d^\top y:(x,y)\in\Omega,\ f^\top y\le\varphi(x)\}$.
- **KKT / strong-duality single-level reformulations (Problems 6/7 in the paper):** replace
  `y∈S(x)` by stationarity + dual feasibility + complementarity (KKT) or by primal feasibility +
  dual feasibility + strong duality. **This is what our solver builds.**

### 2.2 What our solver actually builds

`Model_Builder::hpr()` (`incl/util/model_builder.hpp:78`) creates the primal variables and the
`Ax+By≥a`, `Cx+Dy≤b` rows plus the leader objective. `Model_Builder::dual_lower_level()`
(`incl/util/model_builder.hpp:192`) then appends the lower-level KKT system, using the
`μ = −y` substitution so the stationarity rows read

$$
-\,D^\top \lambda + \lambda_{\text{lb}} - \lambda_{\text{ub}} = -\,d_l ,\qquad \lambda,\lambda_{\text{lb}},\lambda_{\text{ub}}\ge 0 .
$$

`add_complementarity_slacks()` (`mps_aux_problem.hpp:125`) turns each optimality condition into an
explicit complementarity pair `(slack, dual)` of one of three kinds
(`enum class Compl_Kind { CONSTRAINT, VAR_LB, VAR_UB }`, `mps_aux_problem.hpp:84`):

| Kind | Complementarity | Slack column | Notes |
|---|---|---|---|
| `CONSTRAINT` | `s_i ⊥ λ_i` for row `i` of `Cx+Dy≤b` | added slack `s_i` | one per LL inequality |
| `VAR_LB` | `(y_j−lb) ⊥ λ_{lb,j}` | `y_j` itself if `lb=0` (Tier-1), else slack `s_{lb,j}` | one per LL var with finite lb |
| `VAR_UB` | `(ub−y_j) ⊥ λ_{ub,j}` | slack `s_{ub,j}` | one per LL var with finite ub |

Pairs are registered with the fork via `addComplementarityPair()`
(`incl/util/highs/hgs_c_wrapper.hpp:385`), and only those **surviving presolve** are registered
(`mps_aux_problem.hpp:245`). Branching fixes one side to zero (`fix_ub_to_zero`,
`mps_aux_problem.hpp:554`); intersection cuts are described in `docs/intersection_cuts.md`.

Let **`k` = number of registered complementarity pairs.** DFS reaches a leaf at depth ≈ `k`; the tree
is worst-case `2^k`. **`k` is the master cost driver.**

### 2.3 The two layers of presolve

| Layer | Where it acts | In the paper | In our code |
|---|---|---|---|
| **Model-level** | the bilevel model `(1)` *before* reformulation | the entire paper | **not yet done** |
| **Reformulation-level** | the complementarity system *after* KKT is built | — (paper predates it) | `HPresolve::complementarityBoundTighten`, Phases 1 & 2 (both directions) |

These compose: model-level reductions shrink `k` before the pairs exist; reformulation-level presolve
then resolves the sides of the pairs that remain. **The paper lives entirely in the empty top row of
this table** — that is the opportunity.

Our current reformulation-level presolve, for reference:

- **Phase 1** (primal direction, in `HPresolve::complementarityBoundTighten`): interval arithmetic on
  each LL row. If the slack `s_i` is provably `> 0` for all feasible points
  (`b_i − max activity(Cx+Dy) > ε`), the row can never be tight, so fix `λ_i = 0`. This resolves and
  removes that `CONSTRAINT` pair. It is a *safe, computable special case of Theorem 3* (see §4.6).
- **Phase 2** (dual direction, in `HPresolve::complementarityBoundTighten`): the intended mirror of
  Phase 1 — when `λ_i` is provably strictly positive, complementarity forces the complementary side to
  0, so a row pair is pinned active (`row_lower = row_upper = b_i`) and a column pair has its slack
  fixed to its lower bound. **DISABLED by default (gated behind an environment switch, since removed): the
  implementation is unsound as written.**

  > **Why it is disabled (measured).** The trigger is `implColLower[λ_i] > ε`. `implColLower` is
  > HiGHS's *implied/soft* column bound used for reasoning, **not** a committed global lower bound on
  > `λ`, so hard-fixing the complementary primal side from it is invalid. Enabling Phase 2 turns
  > *every* instance where it fires — the entire bmilplib family, and it acts on ~145 column pairs of
  > `bmilplib_410_8` alone — from `Optimal` into **spurious `Infeasible`**. It is kept, gated off, for
  > future work: a sound variant must gate on a *committed hard* bound (`col_lower_[λ_i] > ε`, which
  > is safe but essentially never positive without finite `λ` bounds) or on derived finite `λ` bounds
  > (E3). Phase 1 is unaffected and always on.
  >
  > A now-retracted earlier version of this note claimed Phase 2 was "correct but empirically
  > subsumed / byte-identical to baseline." That was a **measurement error**: the two comparison
  > binaries dynamically linked the same `libhighs.so` (all presolve logic lives in the lib, not the
  > solver binary), so the two presolve versions were never actually compared; and the `beers_` ctests
  > pass on `Infeasible` (`check_kkt_bounds.py`), hiding the regression. The lesson — *rebuild and
  > diff the library, and never let the test harness treat `Infeasible` as success* — is recorded in
  > `docs/measured_negatives.md`.

---

## 3. The central caution

> **Linear bilevel problems do not possess the Independence of Irrelevant Constraints (IIC) property.**

In single-level optimization, adding a constraint that is satisfied at the optimum never changes the
optimum. The paper (Def. 1, and the discussion around Fig. 1) shows this **fails for bilevel**:

- Adding an inequality to the **follower** that is *inactive at the bilevel optimum* can still change
  the rational reaction set `S(x)`, the value function `φ(x)`, and therefore the bilevel optimum
  itself (Fig. 2 in the paper illustrates the reaction "swinging" to a different vertex).
- Consequently it is **invalid to use the HPR to presolve the original problem** (paper, §2/§3.1,
  Fig. 1): a lower-level constraint that is redundant in the joint HPR polyhedron `Ω` may be
  *reaction-defining* for some leader choice `x`.
- This also breaks naive cutting-plane schemes that "develop" the lower-level problem, and it is why
  bound *tightening* applied directly to follower variables is unsafe — Fig. 1 in the paper shows the
  optimum moving when a lower-level bound is tightened.

**Why our current presolve is safe.** `M_presolve_complementarity_pairs()` runs *after* the KKT
conditions are already encoded. It never deletes a follower constraint on HPR-feasibility grounds; it
only deduces which side of an already-present complementarity is forced. It therefore cannot violate
IIC. **Any new model-level pass we add (§4, §5) must clear the same bar** — see the checklist in §8.

The safe escape hatches the paper proves:

- **Theorem 1** — a *follower-independent* leader constraint (`uᵀx ≥ w`, involving `x` only) may be
  moved to the follower without changing `F`. Hence tightened leader bounds can be added to the
  reformulations (Problems 6/7). Adding follower-independent material is safe.
- **Theorem 3** — a follower constraint that is *strictly inactive at the bilevel optimum* may be
  moved to the leader while retaining that optimum. Moving it out of the follower removes its
  complementarity.
- **Theorem 2** — duality fixing of follower variables based on objective/column signs is correct
  (subject to the `f_i = 0` tie caveat).

These are stated verbatim in §9.

---

## 4. Carry-over: paper techniques mapped to our solver

### 4.0 "Doesn't HiGHS presolve already do this?" — the decisive question

HiGHS's own presolve (`incl/highs_bilevel/highs/highs/presolve/HPresolve.cpp`) **does** implement
dominated columns (`dominatedColumns`, L1048), dual fixing (`dualFixing`, L4682), parallel
rows/columns (`detectParallelRowsAndCols`, L7259), substitution and aggregation. So the question is
sharp and correct. The answer is **no for two of these techniques and mostly-yes for one**, and the
fork's source shows exactly why:

1. **Generic reductions deliberately skip complementarity columns.** The fork marks every column that
   participates in a complementarity pair and excludes it from the generic reductions:
   - `HPresolve.cpp:124` — "Mark columns participating in complementarity pairs so that presolve
     avoids them."
   - `HPresolve.cpp:7362` — parallel row/col detection: `if (isComplMember(i) ||
     isComplMember(parallelColCandidate)) continue;` (and L7359 for merges).
   - `HPresolve.cpp:2891, 3125, 3402, 6800` — `substitute`/`substituteFreeCol`/aggregator never
     substitute out a complementarity-pair column.
   The **only** complementarity-aware reduction is our custom `complementarityBoundTighten` (L5732),
   i.e. Phase 1. This is by design: generic reductions are not complementarity-safe (cf. the fixes
   already needed — clearing `complementarity_pairs_` in LP copies, the `flushDomain` continuous-column
   fix). **Every follower variable, its bound slacks, and every constraint slack are complementarity
   members, so generic HiGHS presolve does not touch them.**

2. **HiGHS's `dualFixing` reasons about the *model* objective, which is the *leader* objective.** After
   reformulation the objective is `c·x + d·y`. The **follower** objective `f = dl` is *not* in the
   objective — it sits in the RHS of the stationarity rows (`−Dᵀλ + λ_lb − λ_ub = −dl`). HiGHS's dual
   fixing therefore reasons about leader preferences over `y`, not about the follower LP, and cannot
   reproduce the paper's follower duality fixing even in principle.

3. **The reformulation masks follower-block parallelism.** Two originally-parallel follower rows
   `i, j` receive distinct slack columns `s_i, s_j`, distinct duals `λ_i, λ_j`, and separate
   stationarity contributions, so they are no longer parallel in the augmented matrix; likewise
   parallel follower *columns* land in different stationarity rows. HiGHS's parallel detection cannot
   see the parallelism that existed in the bilevel model — it is only visible **before** reformulation.

**Consequence.** The paper's techniques and HiGHS presolve are **complementary by construction, not
redundant.** The only place to capture duality fixing and follower-block parallelism is the
*model level, before the complementarity pairs are built* — exactly the paper's layer. Doing it there
is also *safer*, because it happens before the fragile complementarity structure that generic HiGHS
reductions must tiptoe around even exists.

Per-technique verdict:

| # | Technique (paper §) | Reduces `k`? | Already done by HiGHS? | Effort | Status |
|---|---|---|---|---|---|
| 4.1 | Duality fixing (Thm 2, §3.4) | **yes** (removes VAR_LB+VAR_UB pairs + column) | **No** — cols are compl. members (L7362 skip); HiGHS uses leader obj, not `f=dl` | low | missing |
| 4.2 | Bound moving (Obs. 1, §3.1) | **yes** (removes a bound pair) | **No** — moving a bound *out of the follower* is a bilevel-model act HiGHS can't infer | medium | partial (Tier-1) |
| 4.3 | Leader bound strengthening (§3.1) | no (tightens LP / McCormick) | **Mostly yes** — leader vars are *not* compl. members, so HiGHS propagates them. Additive only for (a) full LP-based OBBT and (b) tightening *before* McCormick constants are baked in | medium | see 4.3 |
| 4.4 | Parallel columns (§3.2) | **yes** (fewer LL vars ⇒ fewer bound pairs) | **No** for the follower block — masked by stationarity + skipped by L7362 | medium | missing |
| 4.5 | Parallel rows (§3.3) | **yes** (fewer LL rows ⇒ fewer constraint pairs) | **No** for the follower block — slacks break parallelism | medium | missing |
| 4.6 | Move inactive follower constr. → leader (Thm 3) | **yes** | Partial — Phase 1 is the safe computable special case | — | partial (Phase 1) |

### 4.1 Duality fixing (Theorem 2) — *lowest effort, safe, removes pairs*

**Paper rule (their `Dy ≥ b−Cx` convention).** For follower variable `y_i`:
(i) if `f_i > 0` and `D_{·i} ≤ 0` (whole column) → fix `y_i = lower bound`;
(ii) if `f_i < 0` and `D_{·i} ≥ 0` → fix `y_i = upper bound`.
The `f_i = 0` case is excluded (under the optimistic rule the follower response is ambiguous; fixing
could destroy the leader-preferred tie-break).

**Correct signs for OUR `Cx + Dy ≤ b` convention** (derived by flipping the row sense; `f ≡ dl`):

```
if dl_i > 0 and column D[:,i] >= 0 for every LL row  ->  fix y_i = lb_i
if dl_i < 0 and column D[:,i] <= 0 for every LL row  ->  fix y_i = ub_i
skip if dl_i == 0 (optimistic tie; see E5)
```

*Why:* with `Cx+Dy≤b`, if `D_{·i} ≥ 0` then decreasing `y_i` relaxes every LL row, so the follower
(minimizing, `dl_i>0`) drives `y_i` to its lower bound and stays feasible for all `x`. Symmetric for
the upper bound.

**Payoff.** Fixing `y_i` to a bound removes its column *and both* its `VAR_LB`/`VAR_UB`
complementarity pairs — a direct `Δk = −(1 or 2)` per fixed variable.

**Code touch-points.** Read `Instance_Data.dl` and the columns of `D` (a `D_cols` view already exists
in `M_presolve_complementarity_pairs`, `mps_aux_problem.hpp`). Do the sign test *before*
`add_complementarity_slacks()` builds the pairs, fix the variable's bounds equal, and skip registering
its pairs. Keep the fixed value in `M_original_ubs`-style bookkeeping for reporting.

### 4.2 Bound moving (Observation 1 / §3.1) — *highest payoff*

**Paper.** Rather than *tightening* a follower bound in the follower (unsafe, Fig. 1) or leaving a
redundant follower bound in place, **move the bound to the leader**. Observation 1 states we may add
all follower-independent leader constraints (including leader-variable bounds) to the reformulations,
and notes explicitly: *"in the KKT reformulation, moving follower bounds to the leader results in
fewer KKT complementarity conditions."* The paper also flags that whether to (a) remove a redundant
bound, (b) move it to the leader, or (c) tighten it, has a "heterogeneous" effect and must be decided
numerically.

**Payoff for us.** Every follower bound with a finite value spawns a `VAR_LB`/`VAR_UB` pair. If OBBT
over `Ω` (see §4.3) proves a follower bound is implied, moving it to the leader (as a leader-side
constraint on `y`) makes its complementarity pair vanish: `Δk = −1` per moved bound. This directly
generalizes the existing **Tier-1** treatment (the `lb = 0` no-slack special case already in
`add_complementarity_slacks()`), which is the degenerate instance of "the bound doesn't need its own
complementarity."

**Code touch-points.** Extend the Tier-1 logic and the `M_original_ubs` bookkeeping: when a follower
bound is proven redundant/implied, emit it as a leader row instead of a follower-bound complementarity.

### 4.3 Leader bound strengthening (§3.1)

**Paper.** Tighten leader bounds by `min/max{ x_i : (x,y) ∈ Ω }` (their Eq. 5); tight follower bounds
that *live in the leader problem* can be derived analogously. This is safe because it uses only the
shared set `Ω` and follower-independent constraints (Thm 1). The paper stresses this OBBT is
computationally costly.

**Mostly already done by HiGHS — narrow additive value.** Leader variables are *not* complementarity
members, so HiGHS presolve already runs propagation-based bound tightening on them on the
reformulation. Re-implementing generic propagation would be redundant. The genuinely additive pieces
are only two:

1. **Full LP-based OBBT** (`min/max{x_i : (x,y)∈Ω}`, paper Eq. 5). HiGHS does *propagation*, not a
   per-variable OBBT LP by default; OBBT can find bounds propagation cannot. Costly, so gate it.
2. **Tightening before McCormick construction.** The linearized strong-duality valid inequalities are
   built by *us* in `solver.h` before HiGHS ever sees the model, and the McCormick constants are
   *baked in* from the bounds at that moment. HiGHS presolving afterward cannot retighten a loose
   McCormick term. So any bound we want reflected in McCormick must be tightened **before** the
   valid-inequality step — this HiGHS cannot do for us.

Net: skip generic leader propagation (HiGHS has it); implement OBBT only where it feeds McCormick or
enables §4.2 bound-moving.

### 4.4 Parallel columns (§3.2)

**Paper.** In the follower LP for fixed `x`, two columns `D_{·i} = α D_{·j}` (`α ≠ 0`) are parallel and
can be aggregated. Cited as common and beneficial in single-level libraries.

**Payoff/caution for us.** Aggregating parallel follower columns removes a follower variable ⇒ removes
its bound pairs (`Δk < 0`). Must be done **inside the follower block** and must preserve the coupling
through `C`/objective; do not merge a follower column with anything touching the leader in a way that
changes `S(x)`.

### 4.5 Parallel rows (§3.3)

**Paper.** Merge parallel follower rows. Empirically rare (8 of ~600 instances) but occasionally
decisive: **≈60× speed-up on `neos-1109824`**, where ≈⅓ of constraints were removed; mixed or slightly
negative on others (`gmu-35-40`, `acc-tight5`, `rocI-4-11`).

**Payoff for us.** Fewer follower rows ⇒ fewer `CONSTRAINT` pairs (`Δk < 0`). The heterogeneity the
paper reports is an argument for the *adaptive* application in E1: apply only if `Δk` improves.

### 4.6 Moving inactive follower constraints to the leader (Theorem 3)

**Paper.** If `(x*, y*)` is bilevel-optimal and follower row `i` is strictly inactive there, moving row
`i` from follower to leader keeps `(x*, y*)` optimal — and removes a complementarity.

**Relation to our code.** We cannot know `(x*, y*)` a priori, but our **Phase 1** presolve
(`mps_aux_problem.hpp:720`) is the safe, computable specialization: if a row is *provably* never tight
over the whole feasible region (`b_i − max activity > ε`), fixing `λ_i = 0` achieves the same effect —
the constraint no longer contributes a live complementarity. E2 (below) generalizes this from
"provably never tight" to "conditionally implied."

---

## 5. Extensions and genuinely new techniques

These exploit structure the 2021 paper did not have (explicit registered complementarity pairs, a
complementarity B&B, and an intersection-cut engine).

### E1 — Presolve objective = minimize `k` (reframing + adaptive application)

The paper treats "moving bounds reduces complementarity count" as an aside and reports *heterogeneous*
effects with no mechanism to choose. Make `Δk` the **explicit objective**: run duality fixing (4.1),
bound moving (4.2), never-tight detection (Phase 1), and parallel row/col aggregation (4.4/4.5) in a
fixpoint loop, and **commit a reduction only if it strictly lowers `k`** (or lowers a cheap proxy such
as pairs × LP-density). This directly answers the paper's "heterogeneous effect" lament with an
instance-adaptive policy, and it is measurable via the `Δk` instrumentation in §6.

### E2 — Complementarity implication / conflict probing *(genuinely new)*

Because every pair is explicitly registered, we can **probe** the disjunctive structure before/at the
root:

```
for each pair p in registered pairs:
  for each side s in {slack=0, dual=0}:
    tentatively impose side s
    propagate through LP bounds + stationarity rows (reuse Phase-1/2 propagators)
    record:
      - forced fixings on OTHER pairs         -> implications  (p.s => q.t)
      - infeasibility                          -> conflict     (p.s is impossible => fix p to other side)
      - pairwise infeasibility (p.s AND q.u)   -> conflict clause over disjunctions
```

Outputs and their uses:

- **Unconditional conflicts** → additional fixings (extra `Δk`), stronger than Phase 1 because they
  use the full LP, not just interval arithmetic.
- **Implications `p.s ⇒ q.t`** → a branching *order* / priority (branch parents before children) and
  in-tree propagation.
- **Pairwise conflict clauses** `¬(s_i=0 ∧ s_j=0)` → conflict cuts over the disjunctions, complementary
  to the geometric Balas cuts in `docs/intersection_cuts.md`.

This is the pairwise/`k`-wise generalization of the paper's single-pair Phase-1 argument. The paper
has no analogue because it operates before any complementarity structure exists. Highest research
upside; pairs naturally with the existing cut engine.

### E3 — Dual OBBT → finite λ bounds → strengthened intersection cuts

`docs/intersection_cuts.md` records that **strengthened Balas / Jeroslow-type cuts are unavailable
because the dual variables `λ` are unbounded above** (we deliberately avoid big-M). Fix this *without*
big-M: run OBBT on the duals,

```
lambda_ub_i = max { lambda_i : stationarity ∧ dual feasibility ∧ (x,y)∈Ω }
```

Any finite `lambda_ub_i` obtained is a **valid, derived** bound (not an arbitrary big-M), and:

- if `lambda_ub_i = 0` → row `i`'s dual is pinned → resolve/remove that `CONSTRAINT` pair (`Δk`);
- if `lambda_ub_i` finite → enables the **strengthened** one-sided intersection cut / lift-and-project
  on the dual side, which the doc currently rules out.

This simultaneously strengthens the paper (which never bounds duals) and our cut engine. Cost is a set
of LPs, amortizable and adaptive (only run where a cut would benefit).

### E4 — Reduced-cost duality fixing (sharper than Theorem 2)

Theorem 2 is a pure *sign* test. Strengthen it with actual LP information: at the HPR/relaxation
optimum, follower variables that are non-basic with nonzero reduced cost across the optimal follower
face can be fixed even when the crude sign test fails (e.g. mixed-sign columns that are nonetheless
dominated at the relevant `x`). This catches fixings Thm 2 misses. Must respect the tie caveat (E5).

### E5 — Handling the optimistic-tie case the paper skips

The paper explicitly drops `f_i = 0` (Thm 2) and the broader case of an ambiguous follower response,
because under the optimistic rule fixing the variable could discard the leader-preferred tie-break.
Our vertex-enumerating complementarity B&B *can* resolve optimistic ties correctly: keep the pair but
attach an **optimistic tie-break preference** (a lexicographic secondary objective / branching bias
toward the leader-preferred value). This converts the paper's documented gap into a handled feature —
a clean, citable contribution.

### E6 — The benchmark the paper asks for

The paper's stated "urgent need": better, more heterogeneous test libraries and reporting that
*separates* presolve effect from solve effect (their speed-up factor `s_i`). We already have the
scaffolding: `scripts/compare_solvers.py`, `scripts/compare_branching.py`,
`scripts/experiment_cut_modes.py`, and `Testing/`. Extend it to report **`Δk` (pairs removed per
technique)** next to node counts and wall-clock — a dimension the paper could not report because it
did not solve via complementarity B&B. This is both the validation harness for E1–E5 and a paper-worthy
artifact in its own right.

---

## 6. Implementation roadmap

Ordered for compounding value and risk control:

1. **Duality fixing (4.1 / E4).** Lowest effort, safe, removes pairs. Sign test over `Instance_Data.dl`
   and columns of `D`; fix the variable and skip its pairs in `add_complementarity_slacks()`
   (`mps_aux_problem.hpp:125`). **Use the `≤`-convention signs in §4.1, not the paper's.** Guard
   `|dl_j| ≤ ε` (defer to E5). *First concrete PR.*
2. **`Δk` instrumentation (E6).** Extend the complementarity-pair breakdown reporting
   (its print gate was deleted 2026-09-11; re-add one)
   (`mps_aux_problem.hpp:255`) to log pairs removed per technique; surface in the compare scripts.
   Do this second so every later change is measured.
3. **Bound moving (4.2) + leader/follower OBBT (4.3).** OBBT over `Ω`; move implied follower bounds to
   the leader by extending the Tier-1 path and `M_original_ubs` bookkeeping.
4. **Complementarity probing (E2).** The novel centerpiece; reuse the Phase-1/2 propagators as the
   probing kernel. Emit fixings + implications + conflict clauses.
5. **Dual OBBT for finite λ bounds (E3).** Pairs with the intersection-cut work in the fork; feed
   `docs/intersection_cuts.md` strengthening.
6. **Parallel rows/columns (4.4/4.5)** and **optimistic tie handling (E5)** as follow-ups, gated by the
   E1 "apply only if `Δk` improves" policy.

Each step is independently shippable and independently measurable via step 2.

---

## 7. Implementation architecture: lower-level presolve

The natural place for the model-level techniques (§4.1, 4.2, 4.4, 4.5) is a dedicated **lower-level
presolve pass that runs before the KKT reformulation is built**. This section fixes the architecture,
the safety mechanism, and a two-stage delivery plan.

### 7.1 The pivotal correctness rule

> A lower-level reduction is safe **iff its certificate uses only the follower's own constraints,
> parametric over all `x ∈ X` — never the coupling rows `Ax+By≥a`, never the leader objective.**

This is the operational form of "IIC fails" (§3). Feeding the *joint* KKT/HPR model to generic presolve
is unsafe precisely because presolve then uses the leader rows and joint objective and will declare
lower-level rows redundant that are reaction-defining for some fixed `x`.

### 7.2 The standalone follower model *is* the safety mechanism

Build a standalone model containing **only**:

- follower rows `Cx + Dy ≤ b`,
- follower variable bounds,
- follower-*independent* leader material (x-only rows + leader variable bounds — safe by Theorem 1),
- `x` present as a **free-ranging variable over `X`** (never fixed).

Then *any* redundancy or domination that a generic presolver finds on this model is automatically
follower-valid over all `x ∈ X`. The model composition enforces the paper's rule mechanically — it is
not merely a convenience, it is the guard. This is the strongest reason to keep the pass standalone.

### 7.3 The linchpin: objective = follower objective

Set the standalone model's **objective to the follower objective `f = dl`**. Then HiGHS's existing
`dualFixing` / `dominatedColumns` (`HPresolve.cpp:4682, 1048`) compute *exactly* the paper's Theorem 2
duality fixing, with no reimplementation. (On the real reformulation this is impossible — there the
objective is the leader's `d`, and `f` lives in the stationarity RHS; see §4.0.)

Two guards this choice forces:

- **`isLeaderVar` guard.** `x` has zero follower-objective coefficient, so `dualFixing`/`substitute`
  would fix or eliminate `x` — invalid (it is a leader decision ranging over `X`). Add a guard
  analogous to the existing `isComplMember` guard (`HPresolve.cpp:7362`): reasoning *with* `x` is
  allowed, acting *on* `x` (fix/substitute/delete) is forbidden.
- **Skip `dl_j == 0`** (optimistic-tie ambiguity, Thm 2 / E5).

### 7.4 Detection vs. resolution — the policy layer

Reuse the presolver for *detection*; a bilevel policy decides the *action*. This split is where
correctness lives — the policy must **reject** most of what generic presolve would gladly do.

| Detection | Bilevel resolution | Δk |
|---|---|---|
| Follower var dominated / dual-fixable (obj = `f`) | Fix `y_j` to bound; drop column + its VAR_LB/VAR_UB pairs | −1/−2 |
| **Exactly** parallel / duplicate follower rows | Merge; drop the duplicate row + its CONSTRAINT pair | −1 |
| Follower var bound tightened by propagation | Do **not** tighten in follower. If now redundant, drop it (→ leader); else keep | −1 or 0 |
| Follower row redundant **within the follower system** (implied for all `x∈X`) | Move to leader / drop pair (safe subset of Thm 3) | −1 |
| Follower row redundant only via leader rows / joint objective | **REJECT — keep it** (IIC trap) | 0 |
| Any reduction fixing / substituting an `x` column | **REJECT** | 0 |

The last two rows are the entire content of the paper's warning.

### 7.5 Component layout

Keep the pass as a **model-to-model transformation**, fully decoupled from the KKT builder:

```
Instance_Data  ──►  LowerLevelPresolver  ──►  ReducedBilevelModel + BilevelPostsolve
(raw bilevel)         (NEW)                       │
                                                  ▼
                                     Model_Builder / MPS_AUX_Problem   (unchanged, smaller input)
                                                  ▼
                                     HiGHS complementarity B&B + Phase 1/2   (unchanged)
                                                  ▼
                                     BilevelPostsolve.recover(solution)  ──► report / verification
```

- **`LowerLevelPresolver`** (new, e.g. `incl/highs_bilevel/lower_level_presolve.hpp`): builds the
  standalone follower model (§7.2, obj = `f` per §7.3), runs whitelisted detection, applies the policy
  table (§7.4), and emits a `ReducedBilevelModel` (removed cols/rows + a list of leader-side
  constraints to append) plus a `BilevelPostsolve` record.
- **`BilevelPostsolve`**: reinserts fixed follower variables at their values; merged/moved rows do not
  change primal values. Required so the solution verification still checks the **original** complementarity set.
- **Downstream is untouched** — it simply receives a smaller model. That decoupling is what makes the
  pass shippable and testable in isolation.

### 7.6 Two-stage delivery (reuse line drawn deliberately)

**Stage 1 — outside the main model: HiGHS as an LP *oracle* + a few directly-coded rules.**
Duality fixing (a sign test) and exact-parallel-row detection (row hashing) are ~30 lines each —
cheaper to write than to scrape reductions back out of a `HighsPostsolveStack`. Use HiGHS itself only
for the parts that genuinely need an LP solver: the OBBT / redundancy certificates ("is this follower
row or bound implied over `X`?"). This avoids the impedance mismatch of translating HiGHS's internal
postsolve into our bookkeeping — the part most likely to be buggy.

**Stage 2 — inside the main model: the deep reuse.** Add bilevel structure to `HighsModel` —
`HighsBilevelData { follower_cols, follower_objective, lower_level_rows }`, mirroring the existing
`complementarity_pairs_` member — add the `isLeaderVar` guard, and run a follower-objective-aware pass
as the first phase of `HPresolve`, reusing `dualFixing` / `detectParallelRowsAndCols` natively. This is
where reusing the implementations actually pays off.

**Keep it additive and gated, not a hard fork.** Guard every bilevel reduction on
`if (model->bilevel_.has_value())`. It costs nothing, it is the pattern the fork already uses for
`complementarity_pairs_`, it preserves re-baselining against upstream HiGHS, and it matches commit
`24134c7` ("only highs_bilevel_solver uses the fork"). The result is a full bilevel solver that still
leaves vanilla HiGHS working.

### 7.7 Tests to pin down first

- **Postsolve correctness**: golden test — identical solution and objective with/without lower-level
  presolve on every existing instance; the verification's max complementarity violation within tolerance.
- **Certificate scope**: assert every removed row carries a follower-only certificate; reject any that
  touched a coupling row. This is the one defect that would silently return a wrong optimum.
- **Δk instrumentation** (E6) from day one, so each rule is measured against the paper's documented
  "heterogeneous effect."

---

## 8. Safety checklist

Apply to **every** model-level reduction before it ships:

- [ ] **Never justify deleting or moving a *follower* constraint by HPR feasibility.** IIC fails
      (§3, paper Fig. 1). Validate against the follower reaction set `S(x)` / value function `φ(x)`,
      not the joint polyhedron `Ω`.
- [ ] **Only follower-independent material may be freely added to the leader / reformulation** (Thm 1).
- [ ] **A follower constraint may move to the leader only if it is strictly inactive at the optimum**
      (Thm 3) or provably never tight over the feasible region (our Phase 1 specialization).
- [ ] **Duality fixing uses the `≤`-convention signs in §4.1** and **skips `dl_j = 0`** (optimistic tie).
- [ ] **Parallel row/column merges stay inside the follower block** and preserve all coupling through
      `C` and the objective.
- [ ] **Derived λ bounds (E3) come from OBBT, never from a hand-picked big-M.**
- [ ] Regression: all existing tests still pass, and the solution verification reports max complementarity violation
      within tolerance on the standard instances.

---

## 9. Theorem reference

Stated as extracted from the paper (paraphrased to our symbols; senses per the paper's `Dy ≥ b−Cx`
convention).

**Theorem 1 (moving follower-independent leader constraints).** Consider a leader constraint
`uᵀx ≥ w` (`u ∈ ℝⁿ`, `w ∈ ℝ`) of bilevel problem (1). Let `F_M` be the feasible set of the problem
obtained by moving `uᵀx ≥ w` to the follower problem. Then `F = F_M`.
*Observation 1:* hence all follower-independent leader constraints — including leader-variable bounds —
may be added to the reformulations (Problems 6/7); and moving follower bounds to the leader in the KKT
reformulation yields **fewer complementarity conditions**.

**Theorem 2 (duality fixing, attributed to ref. [14]).** For every follower variable `y_i`:
(i) if `f_i > 0` and `D_{ji} ≤ 0` for all rows `j` → fix `y_i` to its lower bound;
(ii) if `f_i < 0` and `D_{ji} ≥ 0` for all rows `j` → fix `y_i` to its upper bound.
The case `f_i = 0` is not handled (optimistic-response ambiguity).
*(For our `Cx+Dy≤b` code the signs flip — see §4.1.)*

**Theorem 3 (moving inactive follower constraints).** Let `(x*, y*)` be optimal for (1) and let
follower row `i` satisfy `C_{i·}x* + D_{i·}y* > b_i` (strictly inactive). Then `(x*, y*)` is also
optimal for the problem obtained by moving that row from the follower to the leader.

**Independence of Irrelevant Constraints (Def. 1, negated for bilevel).** Adding a constraint that is
satisfied at the optimum does *not* preserve the optimum for linear bilevel problems: adding an
inactive inequality to the follower can change `S(x)`, `φ(x)`, and the bilevel optimum. Therefore the
HPR must not be used to presolve the original problem.

---

*Prepared as a companion to `docs/intersection_cuts.md`. Sign conventions in this document are stated
for our `Cx + Dy ≤ b` lower-level convention wherever they drive code; the paper's original `Dy ≥ b−Cx`
statements are preserved in §9 for traceability.*

---

# Migrated from source comments (2026-08-14)

# Staged: presolve paper analysis (from source comments)

## Pure-leader column prevalence (from ul_presolve.h, file header)

Measured prevalence of pure-leader columns on the curated set: ~28% of
instances carry pure-leader columns, ~18% are >=50% pure-leader (e.g. the
MIPLIB-split family, atlanta-ip_50_50 at 91%).
# presolve_paper_analysis narrative moved from core presolve source comments

## Pair-safe probing guard: OR30 catastrophe and mode history (from beers/forked/presolve/HPresolve.cpp, complementarityProbing)

commitIntersection may pin a complementarity MEMBER at zero.  That RESOLVES
the pair: releaseResolvedComplementarityPairs drops it, both members lose
colComplMember protection, and the generic reductions then substitute away the
KKT rows they live in.

The deduction itself is sound -- it is the union of the two probe branches,
and it does not cut off the optimum (verified on OR30x100-0.75_4.dat-0 and
OR30x250-0.75_2.dat-50: after every restart presolve the model still admits
the known optimum; no bound, row or pair is violated).  It is nevertheless
catastrophic there.  With the derived lambda upper bounds in place
(derive_and_apply_lambda_bounds, default on) the FIRST RESTART presolve
resolves 100 of the 200 column pairs; the model goes 600 -> 400 cols /
330 -> 230 rows / 300 -> 200 pairs, and the search then makes no progress at
all:

    OR30x100  dual 2193 after 1.45M nodes / 300s   vs  optimal, 2441 nodes, 0.7s
    OR30x250  dual  745 after  834k nodes / 300s   vs  optimal, 12288 nodes, 7.4s

(the "vs" column is the guard on).  Without the lambda bounds probing resolves
nothing here and the instances solve, which is why the regression only shows
up together with them.  Declining a valid tightening is always sound, so the
guard is safe by construction.

Mode history (the former pair-safety mode knob; mode 3 is the only
rule since 2026-11-19):

- 2 = decline only on RESTART presolve rounds -- that is where the damage was
  measured, and the root pass has already banked its non-resolving
  tightenings by then;
- 1 = decline always -- also fixes the two instances but costs
  weish10.dat-100 30960 -> 74138 nodes, hence not the default;
- 0 = old behaviour.
- 3 (default, mechanism-based, round-independent): decline a zero pin on a
  member whose CURRENT upper bound is already FINITE.  Measured root cause:
  what hurts is not the pin's strength but that ub=0 KILLS the pair -- it is
  satisfied at every LP point, so it is never branched on and never yields a
  complementarity cut again.  A member still carrying +inf is exempt: pinning
  it is a genuine strengthening (weish10's single beneficial pin is exactly
  that case, and mode 1 loses it).
