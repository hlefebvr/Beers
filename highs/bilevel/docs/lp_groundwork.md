# LP and simplex groundwork

Changes this fork makes **below** the MIP layer — in `Highs`, `HEkk`, the simplex NLA, and
the LP relaxation. They exist because the bilevel workload is extreme in one specific way,
but almost none of them are bilevel-specific: they are active on **every** model this fork
solves, including plain LPs and MIPs.

That combination — general effect, bilevel motivation — is why this document exists
separately. If you are auditing the fork for behavioural divergence from upstream HiGHS on
non-bilevel models, **this is the file to read**; nothing else in the fork changes results
for a model carrying no complementarity pairs.

Since the LP interface (`lp_solver_interface.md`), all of this lives behind
the default `highs` LP backend. The node-LP reoptimization stack recorded in
the `node_lp_*.md` notes (exact cutoff pricing, reconstruction, persistence,
dual row PRICE, position maps, trace capture) is part of that backend too:
`highs-upstream` executes pristine HiGHS without it and `cplex` has its own
engine. See [the feature table](lp_solver_interface.md#tuned-backend-node-lp-features).

---

## Why the LP layer needed work at all

A KKT reformulation produces a node-LP workload that upstream HiGHS was not tuned for:

- **Node LPs dominate the solve.** Measured 14–24 ms per node on the `xuLarge` family, against
  ~0.3 ms on small `general` instances. The tree is deep (worst case `2^k` in the number of
  complementarity pairs) and each node is a warm re-solve differing from its parent by a
  single bound change.
- **Each re-solve is short.** ~20 simplex iterations is typical. Any per-solve fixed cost is
  therefore paid thousands of times and never amortized, and any running average that resets
  per solve never converges.
- **The dual block is structurally degenerate.** Dual columns carry zero objective cost, so
  vertex selection among them is pivot-order luck. (The MIP-side consequence is handled by
  `HighsLambdaCleanup` — see [`lambda_cleanup.md`](lambda_cleanup.md).)

Everything below follows from those three facts.

---

## 1. Per-solve fixed cost: the node re-solve fast lane

**`highs/lp_data/Highs.cpp`** — `optimizeLpNodeResolve()`, gated by `nodeLpResolveApplicable()`.

`Highs::run()` carries a preamble — `handleInfCost`, `exactResizeModel`,
`completeSolution`, `infeasibleBoundsOk`, a large-matrix-value scan, and the presolve/basis
decision — that is provably a no-op for a warm, unscaled node re-solve from a resident
simplex basis. The fast lane asserts those preconditions and, when they hold, retains only
the bookkeeping that `returnFromOptimizeModel` and the KKT check depend on.

Preconditions are checked, not assumed: if any is unmet — including basis-size mismatches
that would make the `exactResizeModel` skip unsafe — the call defers to the full path. The
large-value matrix scan is additionally cached, since its outcome depends only on the matrix
values and the threshold.

> **Naming history.** Earlier revisions had two lanes, `optimizeLpNodeWarmFast` and
> `optimizeLpNodeLeanScaled`. Both names are gone. The lean lane was **removed** on
> 2026-08-16 after measuring it as a wash — it only skipped provably no-op wrapper work.
> [`node_lp_fast_lanes.md`](node_lp_fast_lanes.md) predates the rename and still uses the old
> names in its section headings; the surviving entry point is `optimizeLpNodeResolve`.

## 2. Warm-start state that upstream discards between solves

Three pieces of simplex state are valid across a bounds-only re-solve but were being rebuilt
or reset each time. Each is now carried, each behind an explicit validity argument.

### 2.1 Density estimates — `HEkkControl.cpp`

Upstream resets the density estimates (`col_aq_density`, `row_ep_density`, `row_DSE_density`,
…) to zero at the start of every solve. They estimate factor and matrix sparsity, which bound
changes do not alter, and they steer the hyper-sparse vs. dense FTRAN/BTRAN/PRICE choices.

Resetting them sends the first iterations of every warm node re-solve down the hyper-sparse
paths regardless of the data — and at ~20 iterations per solve the running averages never
converge. A MIP on a dense LP therefore paid sparse-path overhead on nearly every iteration.
They are now initialised **once per LP** (`info_.densities_initialised`).

### 2.2 Dual steepest-edge weights — `HEkk.{h,cpp}`, `HStruct.h`

DSE weights are carried across re-solves in a scattered vector on `HighsBasis`, guarded by a
**generation stamp** (`matrix_generation_`). Any action that changes the constraint matrix
changes `B`, and hence every weight, so it bumps the generation and weights stamped with an
older one are refused.

The interesting case is what does *not* bump it:

- **`kNewRows` deliberately does not bump.** Appending rows whose logicals are basic leaves
  every pre-existing basic variable's weight exactly unchanged (block-inverse argument, stated
  in `HStruct.h`), and the carried vector stays a valid prefix because column indices do not
  move. `restoreDualEdgeWeights()` supplies weights for the appended rows. This matters:
  cut separation appends rows constantly.
- **`kDelRows` does bump.** Deleting a row renumbers every row variable above it, so the
  scattered vector would need a remap that is not worth its cost — row deletions are an order
  of magnitude rarer here than additions.

Entry points: `restoreDualEdgeWeights()`, `consumeCarriedDualEdgeWeights()`,
`clearCarriedDualEdgeWeights()`. Gate: the `simplex_carry_dse_weights` option.
Derivation and measurement: [`node_lp_fast_lanes.md`](node_lp_fast_lanes.md) §"Carried DSE weights".

### 2.3 The partitioned row-wise matrix — `HEkk.cpp`

The partitioned row-wise matrix stays valid across re-solves where only bounds or costs
changed — the dominant pattern for node LPs, where rebuilding it is `O(nnz)` and dominated
the fixed cost per solve. Its partition follows `nonbasicFlag_`, which is maintained by
pivoting and untouched by bound changes.

It is invalidated by structural and value changes through `updateStatus(LpAction)` /
`invalidateEkk`, and — a subtle case — it must also be rebuilt when the incoming LP is not
the one it was created from *in the same scaled/unscaled space*: `solveLpSimplex` moves the
unscaled LP in for a cleanup solve with identical dimensions but different values. A
wholesale basis install also invalidates the partition, because a stale partition crashes
`HighsSparseMatrix::update` on the next pivot.

### 2.4 Fresh dual values — `HEkkDual.cpp`

`freshDualValuesReusable()` permits reuse of a computed dual solution when the basic index
set is unchanged *and* every effective cost (`workCost_ + workShift_`) is bitwise identical
to the snapshot taken when the duals were computed. Both conditions are necessary: a newly
installed basis decouples `workDual_` from the `computeDual` snapshot, and the values could
coincide on a different LP.

Unconditional since 2026-10-20 (the `HBS_EKK_DUAL_REUSE=0` A/B switch was removed).

## 3. Probing without disturbing the anchor basis — REMOVED

Complementarity probing (see [`compl_probe.md`](compl_probe.md)) tentatively fixes one side of
a pair, propagates and rolls back, thousands of times. This section documented a probe-anchor
API (`probeAnchorStore` / `probeAnchorRestore`) that held the base factorization across those
re-solves. It was deleted once it had no callers -- the probe's own frozen-basis chaining and
objective-limit exits made it unnecessary -- so there is nothing here to audit. `compl_probe.md`
describes what the probe does now.

## 4. Reproducibility hooks

- **Frozen random vectors** — `initialiseSimplexLpRandomVectors`. Freezing them across
  re-solves removes a source of run-to-run variation, but can trigger a pathology; an
  **adaptive backstop guard** in `returnFromSolve` watches a window of per-solve iteration
  counts and latches the freeze off if it degrades. Because `iteration_count_` is cumulative
  across a bounds-only warm re-solve, the guard snapshots it on entry to recover this solve's
  delta. Gate: the `simplex_freeze_random_vectors` option (the `HBS_NO_FROZEN_RANDVEC`
  force-off was removed on 2026-10-20; the guard latch itself is deliberately
  unconditional -- it is the safety net, so there is no opt-out knob).
  Measurement: [`node_lp_fast_lanes.md`](node_lp_fast_lanes.md).
- **`cumulativeSyntheticTick()`** — exposes cumulative simplex work (HFactor's
  `count_pivot*20 + count_entry*10`) so callbacks can gate on "how far has the search got"
  without consulting the wall clock. This is the unit the whole deterministic mode is built
  on; see [`determinism.md`](determinism.md) for why ticks beat LP iterations by ~13× as a
  time proxy.

## 5. Debug-check cost

`HSimplexNla`'s matrix check deep-copies the LP (`O(nnz)`) and compares the whole matrix
against the factor's copy. It is called from every `HEkk::solve()`, which for a MIP means
every node re-solve, so it now returns immediately below `kHighsDebugLevelCheap`. Similarly,
`debugHighsSolution`'s `HighsInfo` copy is guarded by debug level, and the large-value matrix
scan in `Highs.cpp` is skipped when logging is off — it only produced log output at that call
site, and node LPs run with `output_flag` off.

## 6. Cut lifetime in the LP relaxation — `HighsLpRelaxation.{h,cpp}`, `HighsCutPool.{h,cpp}`

The complementarity separators add and retract cuts far more dynamically than upstream
separators do, which exposed lifetime gaps:

- **Node-local cuts — REMOVED.** `addLocalCut` / `removeLocalCutsAfter` installed cuts owned by
  a subtree and unwound them on backtrack; the mechanism was deleted after measuring parity with
  it switched off (`local_cut_rework_brief.md`). `removePoolCuts` survives.
- **Deferred retraction** (`HighsCutPool`). A separator may retract a cut that is still in the
  LP. An in-LP cut has age `-1` and is never selected, so marking it takes it out of
  circulation immediately; the actual deletion is deferred to `lpCutRemoved` or
  `performAging`.
- **`rowBoundsLocallyModified`.** Not a performance change but a correctness guard that lives
  here: a dual proof built while a row bound is pinned node-locally (row-active
  complementarity branching) must not be stored globally. Without it, the search prunes the
  whole tree. See [`implementation_details.md`](implementation_details.md).

## 7. Build-level: `-fno-semantic-interposition`

**`highs/CMakeLists.txt`**, applied to the `highs` target under GCC/Clang on Unix.

Shared `libhighs` defaults to semantic interposition on GCC, which forces calls to exported
functions through the PLT and blocks inlining and optimizing them — LTO respects it too. The
node-LP hot path is call- and branch-bound (`HVector`/`HFactor` method calls across
translation units), so allowing intra-library inlining is the right-shaped win.

This is **FP-safe**: it enables inlining, not fast-math, and produces no FMA contraction
without `-march`, so results are **bit-identical** — unlike `-march=native`. Measured 15–25%
faster node LP on `interdiction55-10` at exactly the same node count and objective, 18/18
ctests passing. Clang accepts it as a no-op.

## 8. MPS reading — `highs/io/HMpsFF.cpp`, `highs/util/stringutil.cpp`

Free-format MPS parsing, unrelated to bilevel except that large instances made it visible:

- Scan for a word and its end position **once** rather than twice.
- Reject words that cannot be section keywords cheaply, before the full keyword comparison
  sequence in `checkFirstWord`.
- Look up each row name of the COLUMNS section **once**.
- Read the clock every 1024 lines rather than per line — reading it costs more than parsing a
  line. The time limit can be overrun by the time to read 1024 lines, which for the largest
  files seen so far is under a millisecond.
- A character-membership table for whitespace scanning (`stringutil.cpp`).

## 9. Dual phase 2 on refuted infeasibility proofs — `HEkk.cpp`, `HEkkDual.{h,cpp}`

Two changes motivated by repeated work on a degenerate LP family (eil33-2
complementarity-RINS search LPs, measured 2026-10-20). The proof rule changes numerical
acceptance; the objective-bound change skips only a previously refuted check:

- **Basic-column noise rule** (unconditional; its environment kill switch was deleted
  on 2026-11-12, before the landing). A possibly-dual-unbounded step is accepted
  only with a proof of primal infeasibility, y^T A x >= y^T b with y = e_p^T B^-1. Every
  basic column other than the leaving one has an exactly zero proof coefficient; the
  product left 1e-10..3e-8 there, and on a basic column with an infinite bound that alone
  exceeded `small_matrix_value` and refuted proofs with gaps of 1e3..1e6. Each refutation
  makes the row taboo and rebuilds, so one infeasible LP ran thousands of rounds. A proof
  refuted only through such noise-sized entries (`small_matrix_value * max(1, max |proof
  entry|)`, infinite bound in the entry's direction; finite-bound entries always count) is
  re-assessed from a once-refined ray: it must then meet the reference criterion.
  Remaining basic noise still refutes the proof. This deliberately differs from donor
  `1cec87538`, whose relative noise-mass/gap allowance accepted an exactly feasible
  LP with a free basic variable equal to 2^31. That rule only excluded points of
  bounded magnitude, which does not establish infeasibility for unbounded columns.
  `hbs_unit_ekk_gates` retains the large-basic feasible control and cases where genuine
  refinement succeeds; the residual-noise case is refused.
  **Evidence, and which rule it measured.** The 2026-10-20 measurement found the trigger:
  eil33-2_0_100's CLNS rung 2 had up to ~8000 refuted proofs (sumInf 1e-9..3e-8, all on
  basic infinite-bound columns), B&B 7.19 -> 2.59 s; at today's tip that trigger is gone
  and the eil33-2 / eilB101 trees do not depend on the rule. A 2026-10-23 census
  counted firings with the **donor** rule (its relative noise-mass bound): enigma-0.5
  native 196 of 24234 proofs (128 accepted only through that bound), general30-30-20 33 of
  3048, eil33-2 1 per arm, nowhere else; those numbers are not the shipped rule's. The
  shipped rule visibly changes the enigma-0.500000 tree (PR #50 review, 2026-11-10, `-t 300`, seeds 0-7):
  7 of 8 seeds need more nodes (geomean 1.066x; seed 0 55,091 vs 37,719 nodes, 11.07 vs
  7.26 s), the same optimum 3 on every seed, and attribution runs put the whole change on
  this rule. The counters (`HEkk::proof_noise_verified_` / `_refused_`) give the shipped
  rule's firing counts.
- **Same-state objective-bound skip** (unconditional; its kill switch was deleted on
  2026-11-12). After a refuted exact objective-bound check, a recheck at the same
  iteration count and the same (exactly equal) updated dual objective is skipped: its
  result is known. Those rounds re-entered the check up to 61 times per iteration (2026-10-20:
  8049 checks on the eil33-2 rung, 405 with the skip, rung 5.9 -> 4.7 s; 2026-10-23: no tree
  change on any of 18 instances). `Highs::objectiveBoundSameStateSkips()` counts it.

---

## Auditing this layer

If you need to establish that the fork does not change results on non-bilevel models, these
are the surfaces to check, in rough order of risk:

| Change | Risk | Argument for result-preservation |
|---|---|---|
| Carried DSE weights (§2.2) | Highest — wrong weights change pivot choice | Generation stamp; `kNewRows` block-inverse argument stated in `HStruct.h`, which also pins `dse_num_col` -- BOTH conditions are needed |
| Partitioned matrix reuse (§2.3) | High — a stale partition crashes on pivot | Invalidated by `updateStatus`/`invalidateEkk`, basis install, and scaled-space change |
| Density carry-over (§2.1) | Medium — changes path selection, not pivots | Densities are heuristic estimates; they steer sparse-vs-dense kernels only |
| Fresh dual reuse (§2.4) | Medium | Basic-index equality plus bitwise cost equality |
| Node re-solve fast lane (§1) | Medium | Every skipped step argued a no-op under the checked preconditions |
| Frozen randvecs (§4) | Low — with adaptive guard | Changes tie-breaking only; guard latches off on degradation |
| `-fno-semantic-interposition` (§7) | Low | Inlining only; bit-identical measured |
| MPS reader (§8) | Low | Parsing only; no numerical path |

**There is currently no CI job covering this.** The arguments above are stated in-source and
were verified by measurement at the time, but no automated check compares this fork against
upstream HiGHS on a non-bilevel benchmark. A MIPLIB-subset regression job is the obvious gap
to close — see "Before this is published" in [`../../../UPSTREAM_DIFF.md`](../../../UPSTREAM_DIFF.md), item 7.

## Related

- [`node_lp_fast_lanes.md`](node_lp_fast_lanes.md) — the original narratives for the fast lane,
  DSE weights, and frozen randvecs, migrated out of source comments. Uses pre-rename symbol
  names (§1).
- [`determinism.md`](determinism.md) — the tick unit, and why wall-clock budgets are irreproducible.
- [`dense_kernel.md`](dense_kernel.md) — a dense-resolve experiment that was measured and
  **removed**; `HEkkDenseResolve.cpp` no longer exists.
- [`lambda_cleanup.md`](lambda_cleanup.md) — the MIP-side answer to dual degeneracy.
