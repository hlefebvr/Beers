# TODO

> **The 2026-09 review remainder lives in `review_backlog_2026_09.md`.**
> That file is the authoritative list of what the ten-domain review found and
> did NOT get fixed on branch `cleanup`: 1 CRITICAL, ~8 HIGH, ~25 MEDIUM, plus
> the test-coverage gap, the refactor remainder, and the two deliberate parks
> (concurrency, greedy determinism). Start there before re-deriving anything.


- [x] **Block structure of the KKT LP (primal P / dual D) — CLOSED, mechanism
  dead under the SD block.** Investigated 2026-07-24, see
  `block_structure_probing.md`. Node-LP decomposition REJECTED (warm dual
  simplex already reclaims it; coupling anti-correlates with tree hardness).
  The probe **dual-side LP skip** (`HBS_PROBE_SKIP_DUAL_LP`, frozen-gated,
  sound, ~14–16% on xuLarge) was re-audited on branch `probe-dual-skip`
  (2026-08-18) once the root-aggregated SD block became the default: the
  block's McCormick rows are structural coupling rows and trip the gate on
  100% of dual forces, so the skip never fires and there is **no sound win**;
  the knob and its diagnostics (`HBS_PROBE_SIDE_STATS`) were deleted with it.
  Gotcha worth keeping: coupling can be a MODEL row (neos-1109824), so any
  such gate must scan all rows, not just appended ones.

## Row-active complementarity branching (Tier 2+3)

- [x] **Increment 6 — row-pair presolve remap.** Done: `rowComplMember`
  protection in `HPresolve` + row-pair remap in `remapComplementarityPairs`;
  interim presolve-off safeguard removed. Default (presolve-on) path is correct.
  Note: presolve removes no rows on these models (complementarity + stationarity
  rows protected), so no row shrink — see `implementation_details.md`.

- [ ] **Pseudocost branching for row pairs.** Row-active branches are currently
  scored only by the product (max-product); pseudocost mode (`-b pseudocost`)
  falls back to the product for them. Structurally there is no difference from a
  column pair — the row residual `b_i − C_i x − D_i y` is exactly the (absent)
  slack value — so add a per-row (or per-pair) pseudocost slot for the
  row-active side and update it from the observed bound change. HiGHS pseudocosts
  are keyed by column, so this needs a small extension.

- [~] **Presolve "force row active" direction (symmetric Phase-2).** Implemented
  in `complementarityBoundTighten` but **DISABLED by default** — it is unsound as
  written. Trigger: `implColLower[λ_i] > ε`; action pins a row active
  (`row_lower = row_upper = b_i`) or fixes a column slack to its lower bound.
  **Regression (measured):** enabling it turns *every* instance where it fires
  (the whole bmilplib family, plus others) from `Optimal` into spurious
  `Infeasible`. Root cause: `implColLower` is an implied/soft bound, **not** a
  committed global lower bound on `λ`, so hard-fixing the complementary side from
  it is invalid. Both branches were gated behind `HBS_ENABLE_PHASE2` (default
  off); **that code has since been removed** — the fresh-interval fixpoint
  rewrite below soundly supersedes it. A sound variant must gate on a
  *committed hard* bound (`col_lower_[λ_i] > ε`) or on derived finite `λ` bounds
  (E3) — the former is safe but essentially never fires without finite `λ` bounds.
  > Note: the earlier "empirically inert / byte-identical" claim was wrong; it
  > came from a flawed comparison (both test binaries dynamically linked the same
  > `libhighs.so`, so the two presolve versions were never actually compared) and
  > from `check_kkt_bounds.py` treating `Infeasible` as a pass. Phase 1 (fix
  > `λ = 0` from a provably positive slack) is unaffected and remains always-on.

- [ ] **Make complementarity intersection cuts work for row ⊥ dual pairs.**
  Currently skipped when row pairs are present (see `docs/implementation_details.md`).
  Structurally nothing fundamental changes: a slack variable and a row residual
  are the same quantity in the complementarity disjunction `s_i ⊥ λ_i` /
  `(b_i − C_i x − D_i y) ⊥ λ_i`. The Balas derivation should extend to the
  row-active case; the current guard is a stopgap, not a design limit.

- [ ] **Investigate the substitution protection for complementarity rows.**
  We currently forbid using a complementarity row as a pivot row in free-column
  substitution (`!isComplRow(row)`). Clarify whether this is actually needed:
  substituting a variable *that appears in* a complementarity row via a
  *different* row is fine (the row stays, in fewer variables); the concern is
  only using the complementarity row *itself* to eliminate a variable, which
  deletes the row. Confirm the exact reductions that can delete a complementarity
  row and whether some are safe (e.g. when the dual is already fixed), and tighten
  the guard to only what's necessary.

- [~] **Fold the outer Phase-2 stationarity fixing into HiGHS presolve.**
  Implemented as the symmetric `lb(λ) > 0 → fix s` rule in
  `complementarityBoundTighten`, but **disabled by default** for the same
  unsoundness reason as the "force row active" item above (it uses HiGHS's
  `implColLower`, a soft bound, as the `λ`-positivity certificate). Was gated
  behind `HBS_ENABLE_PHASE2`; **removed with it** — the fresh-interval fixpoint
  rewrite below is the correct version (committed hard bounds, on-demand
  certificates).

- [~] **Bilevel-safety of generic HiGHS presolve (pre-existing bug).**
  Root cause: complementarity is enforced by branch-and-bound, not encoded in the
  LP presolve sees, so the relaxation is convex while the real problem is
  disjunctive. **Dual** (optimality/objective-based) reductions assume the
  convex-LP optimum is the true optimum and are unsound — the same class CPLEX
  restricts under SOS constraints. Symptoms (presolve on vs presolve off -- via the
  `HBS_PRESOLVE` knob, deleted 2026-09-11 /
  CPLEX): wrong `Optimal` objectives that violate complementarity, and spurious
  `Infeasible` (e.g. T1-6-2 → −134.688889).

  Fix layers:
  - **(1) always-on complementarity verification of the returned solution —
    DONE** (`src/highs_bilevel_solver.cc`; warns loudly; caught
    `milp_30_30_30_2310_10_0` returning a pair-violating "Optimal").
  - **(2) gate dual reductions on `hasComplementarity()` — DONE** (fork:
    `dominatedColumns`, `detectDominatedCol`, `isDualImpliedFree` substitution,
    `removeDependentFreeCols`; primal reductions kept). Fixes the entire T family
    and all pure-integer complementarity-violating "Optimal" results. Monotone-
    safe (disabling reductions cannot regress).
  - **(2b) remap complementarity markers/pairs in `shrinkProblem` — DONE.**
    `shrinkProblem` compresses all per-col/row arrays to new indices but was
    missing `colComplMember`, `rowComplMember`, `rowComplDual` and the
    `complementarity_pairs_`/`_row_pairs_` vectors. After a shrink (only on
    larger instances, ≥50% deleted) these went stale, so `isComplMember` read
    the wrong columns and the (2) guards silently stopped protecting members —
    the reason the guards worked on the small T family but not on `miblp_*`.
    Fixed the pure-integer spurious `Infeasible`.
  - **(2c) gate `dualFixing` and `singletonColStuffing` — DONE.** These were the
    last ungated objective/dual column reductions (Achterberg §4.4 dual fixing;
    Gamrath stuffing) — exactly what SOS/complementarity locks disable in
    CPLEX/SCIP. Fixes the residual sub-optimality on the **entire pure-integer
    family**: 24/24 both-Optimal objectives now match presolve-off / CPLEX
    (`miblp_20_20_50_0110_15_5` = −285.819983, `_15_6` = −566.719901; T family
    exact). This is the column-side "lock" mechanism completed.
  - **(2d) protect members from implied-bound tightening + empty-col fixing —
    DONE.** The interdiction `general*` residual (silently wrong optima, e.g.
    `general20-20-20-20-20-2` = 60 vs true 71.210526) was traced to member
    **dual** columns being pushed/fixed: the big-M follower objective (`d_l =
    100000`) lands in the **stationarity rows**; generic implied-bound tightening
    pushed those `λ` bounds and `emptyCol` fixed them once emptied, collapsing the
    stationarity rows and the KKT. Fix: **never record implied bounds for a
    member** (`changeImplColLower/Upper` early-return on `isComplMember`). This
    keeps `λ` at `[0,∞)` and `isImpliedFree(λ)=false`, so members are neither
    pushed nor substituted out — they stay live in their stationarity rows. This
    single source guard is **necessary and sufficient** (verified by toggling:
    removing it → `general*` wrong at 60; an `emptyCol` guard is *not* needed and
    was dropped as redundant — members never become empty once the source guard
    is in place). Note the implied-free free-col substitution was already gated
    (852ddde96) and off, so the load-bearing effect here is blocking the
    *bound-hardening*, not substitution.
    **Result: interdiction `general*` now matches presolve-off / CPLEX exactly**
    (71.210526, −49.633141, 106.373973, …); objective-comparison sweeps
    interdiction MATCH=6/DIFF=0 (was 0/5), pure-integer MATCH=24/DIFF=0. 13 hbs_
    tests pass. **The whole "strip-then-gate" hypothesis is now vindicated: the
    complementarity-linkage-aware presolve is correct AND aggressive across all
    tested families (pure-integer, mixed-integer/bmilplib, interdiction, T) — no
    standalone architecture or SOS reformulation needed.**
  - **(3) reference-optimum regression net — DONE.** `check_kkt_bounds.py` now
    consults `tests/reference_optima.txt` (known optima from CPLEX + presolve-off
    for T1-*, miblp_*, general*, bmilplib_*): it FAILs on spurious `Infeasible`,
    on a wrong `Optimal`, and on a time-limit incumbent that beats the reference.
    Added `hbs_miblp_20_20_50_0110_15_5` and `hbs_general20-20-20-20-20-2` ctests;
    existing T1-6-2/bmilplib tests are now real correctness checks. 15/15 pass.
    Any future ungated reduction that reintroduces a silent wrong answer now
    fails CI instead of passing.

  **Reference: what CPLEX does (SOS1-KKT solver, the correct baseline).** CPLEX
  models each complementarity as an SOS1 set and, with reformulation disabled
  (`CPXPARAM_Preprocessing_SOS1Reform/SOS2Reform = -1`, now set in
  `cpx_c_wrapper.hpp` — CPLEX 22.12 param ids 2230/2231; values -1=none,
  0=auto-default, 1=logarithmic-linear), enforces them by **SOS branching**, not
  big-M/binary. Its presolve is **SOS-aware**: it presolves aggressively *and*
  correctly. Measured (presolve on, reform off):
  - `T1-6-2`: "eliminated 69 redundant SOS constraints" (77→8) + 125 rows + 197
    cols removed; keeps 8 SOS (0 binaries/indicators); optimum −134.688889.
  - `miblp_20_20_50_0110_15_5`: "eliminated 22 redundant SOS" (50→28) + 29 rows +
    51 cols; optimum −285.819983.
  The lesson for our HiGHS side: a *complementarity-aware* presolve can remove
  redundant complementarities (our Phase-1, but CPLEX proves far more) **and**
  rows/cols safely. Our bug is that we strip complementarity before presolve and
  apply LP-only reductions. Target: make HiGHS reductions complementarity-aware
  (or the standalone architecture, §7), matching CPLEX's SOS-awareness.

- [x] **Pair release — the SOS-redundancy-elimination analogue — DONE.**
  Previously a resolved pair (one side fixed to 0) stayed in the pair vectors
  and its members stayed flagged forever, so the surviving partner remained
  frozen and no cascade of generic reductions could follow — the reason CPLEX
  removed 125 rows/197 cols on `T1-6-2` while we removed nothing. Now
  (`releaseResolvedComplementarityPairs` / `dropResolvedComplementarityPairs`,
  called from `complementarityBoundTighten` and the top of `shrinkProblem`):
  once a side is pinned at zero the pair is erased from the model's pair
  vectors and the member flags are rebuilt, releasing the survivor to
  substitution/aggregation/implied bounds; a side removed at a *nonzero* fix
  value (tracked via `complColFixValue` in `removeFixedCol`; previously a
  silent latent bug) forces the partner to zero first; a hard `lb(λ) > 0`
  pins its row active (the sound, committed-bound version of Phase 2). Since
  `hasComplementarity()` reads the live vectors, the global dual-reduction
  gates lift automatically if *all* pairs resolve (the LP is then exact).
  Two gate fixes in the same change: the aggregator now refuses a
  complementarity row as pivot and refuses non-equation pivots under
  complementarity (dual-implied-free inequality substitution is a dual
  reduction — the colPresolve site was already gated, the aggregator site was
  not); conversely both sites now *allow* substitution through equations
  under complementarity (exact Gaussian elimination, primal-safe).
  Measured (baseline → new, objectives all matching references):
  `T1-6-2` presolved 77r/197c → 72r/192c, nodes 9 → 1;
  `miblp_20_20_50_0110_15_5` restart round resolves 15 → 22 column pairs
  (CPLEX eliminates exactly 22 SOS here); `bmilplib_410_8` restart resolves
  210/410 column pairs (baseline 0). 15/15 hbs_ tests pass.

- [x] **Fresh-interval fixpoint tightening — the detection fix — DONE.**
  `complementarityBoundTighten` rewritten: a fixpoint loop of *freshly
  computed* interval arithmetic over committed hard bounds (Orig residual
  sums, both row senses, both pair sides). Deductions: side provably zero →
  commit it; side provably positive → partner is zero; row pairs: residual
  provably positive → dual zero, residual provably zero or dual provably
  positive → pin row active. Certificates are computed on demand and never
  stored, so the staleness that made the old `implColLower`-based Phase 2
  unsound cannot occur — this soundly supersedes and removes the
  `HBS_ENABLE_PHASE2` code. Chaining (each fixing strengthens the next
  round's residual bounds) is what CPLEX's "eliminated k redundant SOS
  constraints" does. **Result: CPLEX-parity presolve on all measured
  families.** `T1-6-2` resolves 69/77 pairs = exactly CPLEX's 69, presolved
  model 11r/64c (was 72r/192c after release alone, 77r/197c before);
  `miblp` 22/30 = CPLEX; `bmilplib_410_8` 210/410 at the root. 15/15 tests.

  **Where the remaining differences are (measured with `sos1_kkt_solver`,
  presolve-log comparison):**
  - `general20-20-20-20-20-2`: CPLEX eliminates only 4/80 SOS (mechanism
    unknown, likely probing); sizes comparable (CPLEX 96r/192c with explicit
    slack cols vs ours 100r/160c). Only measurable residual gap anywhere.
  - `interdiction55-10`: CPLEX eliminates **0/166 SOS**, reduced model
    167r/387c vs ours 167r/331c — no presolve gap at all, and CPLEX's B&B
    also grinds (root bound 0.0). The interdiction difficulty is **root-bound
    / branching strength, not presolve** — the lever is the "explicit finite
    λ bounds" item below (root strength + enables strengthened intersection
    cuts), plus possibly complementarity probing.

- [x] **Complementarity probing — DONE (infrastructure; inert until λ bounds
  exist).** `HPresolve::complementarityProbing`, run once per presolve call
  late in the main loop: for each live pair, tentatively impose each side of
  the disjunction (dual = 0 / slack = 0 or row pinned active) and propagate
  with an epoch-stamped bound overlay (pure primal interval arithmetic,
  pair-aware: a side provably positive under the assumption forces its
  partner to zero under it — this bridges implications between pairs).
  Commits: a side whose assumption is infeasible forces the other side; both
  infeasible → problem infeasible; bounds tightened under BOTH assumptions
  are valid for the complementarity-feasible set and are committed as hard
  bounds (union-of-branches argument — the same logic as MIP probing bound
  tightening; note these bounds may cut LP-relaxation points, which is
  intended). Conservative margins (10× feastol, scaled) guard the
  infeasibility verdicts; a global nonzero-visit budget (20× nnz) bounds the
  cost (~1 s on `bmilplib_410_8`). `HBS_PROBING_TRACE=1` prints commits.
  Measured: T1-6-2 6 commits, interdiction55-10 **55 commits** (first
  technique to fire there at all), general20 0; no pair resolutions or solve
  improvements beyond the fixpoint pass yet. **Why it is inert — structural
  finding:** the KKT reformulation decomposes into a primal block (x, y, s in
  the original rows) and a dual block (λ in the stationarity rows), coupled
  ONLY through the pair disjunctions. Probing λ = 0 propagates only in the
  dual block, probing s = 0 only in the primal block, so union commits need
  the pair-rule bridge — and with every λ unbounded above, dual-block
  interval arithmetic is starved. **The unlock is the "explicit finite λ
  bounds" item below (root-bound strength):** finite λ upper bounds would
  activate the dual block for both the fixpoint pass and probing.
  Same change fixes a latent bug: pinning a row active used to relax the
  already-free dual side (a no-op) and kept the inequality's dual-sign claim,
  which is invalid when the pin comes from the complementarity certificate;
  all pin sites now free both row dual bounds.

- [~] **Piece-uniform dual presolve — investigated, REJECTED (for now).**
  Theory: dual reductions are LPCC-valid iff their certificate holds in every
  branch piece; branching only shrinks member column bounds and can force
  complementarity rows to equality, so dual reasoning stays sound if compl-row
  duals are treated as free, member columns are never certificate *sources*
  (`updateRowDualImpliedBounds`), members stay locked, and `dominatedColumns`
  treats compl rows like ranged rows. This would let dualFixing /
  dominatedColumns / stuffing run instead of the global `hasComplementarity()`
  gates. Rejected because in the KKT reformulation the only non-member
  columns are leader `x`, and on all benchmark families `x` appears in the
  lower-level rows (= compl rows, whose duals must be free) — the certificates
  can then essentially never fire. Big audit surface, ~zero payoff. Revisit
  only if instances with a large decoupled leader-only block show up.

## B&B completeness (fixed)

- [x] **Three completeness bugs produced spurious `Infeasible` — FIXED**
  (found via `general20-20-10-20-20-4`, lp-lp, true optimum −201.513514 =
  CPLEX; now a regression ctest + reference optimum):
  1. `backtrackUntilDepth` applied the integer-complement flip to
     complementarity branchings (second child of `ub(s)=0` became `lb(s)=1`);
  2. branching-candidate selection required product `|s|·|λ| > feastol`
     while the leaf test uses `min(|s|,|λ|) > feastol` — violated pairs in
     the gap had no candidate and the node was pruned as if enumerated;
  3. dual proofs (Farkas/objective-bound) built from node-locally pinned
     row bounds (row-active branching) were added to the global cutpool —
     `rowBoundsLocallyModified()` now bails; conflict analysis is fully
     gated under complementarity.
  Diagnostics kept: `HBS_BNB_TRACE`, `HBS_WRITE_MODEL`.

- [x] **Solution checker: per-part test + bound-dual indexing — FIXED.**
  `Solution_Checker::check_complementarity` (shared by all solvers) now uses
  the per-part test `min(|slack|, |dual|) > tol` instead of the
  scale-sensitive product `|slack·dual| > tol` (which flagged CPLEX's
  correct −201.513514 as "Numerical trouble"), and indexes the bound duals
  by their packed list position instead of by variable ordinal (wrong
  whenever only a subset of lower-level variables carries the bound —
  latent on all-bounds families).  sos1_kkt now reports Optimal with
  "Numerics checked" on `general20-20-10-20-20-4`.

## Root-bound strength

- [ ] **Explicit finite bounds on the dual variables λ.** λ are created with
  `UB = +∞`, which loosens the root LP relaxation vs CPLEX. Push finite upper
  bounds (reuse the `lami_plus` values from the separation model) to tighten the
  root and let HiGHS presolve/probing engage.

- [x] **Strategy-value root cuts for the tied-at-0 tree-KNP family — SHIPPED**
  (`highs/bilevel/core/strategy_cuts.hpp`, unconditional since 2026-09-11).
  Structure decoded from `tree-50_1-3-3_004`: forest "influence consensus"
  interdiction — edge rows `a_i − a_j − x_i ≤ 0` (both orientations per tree
  edge), cap rows `a_v + y_p ≤ 1`, unit gate budget `Σx ≤ Λ`; the follower
  owns `a` (LL max Σa) AND the gates `x`; the leader owns only `y` (`Σy ≤ Φ`).
  The HPR bound is 0 because every row only UPPER-bounds `a` — the relaxation
  plays an LL-suboptimal `a = 0`; pure path inequalities (chains of edge rows)
  are LP-implied and worthless. The valid family encodes LL optimality as
  value-function minorants: a unit gate at the head of a subtree's single
  entering edge row blocks it, so the follower can always shield disjoint
  regions (subtree = 1 gate, whole forest component = 0 gates, ≤ Λ gates
  total), giving `Σ w_v a_v ≥ Σ_i W(R_i)(1 − y(R_i))` at every
  bilevel-feasible point (constructive: the shield point is LL-feasible;
  needs `y ∈ [0,1]`, fractional-valid, no integrality argument). Separation
  is an exact tree DP + component knapsack — no LPs; root closure is a
  ~20 ms Kelley loop, cuts added as global rows before B&B. Isolated
  influence columns (edge-less nodes) must be adopted as zero-gate
  components or each silently weakens every cut by its weight. Full sweep
  (TL 30, on/off A/B): all 17 tree instances lift from bound 0–4 to
  17.6–55.9 (≤27 ms, 8–31 cuts), gaps ~100% → 12–41%; rndgraph (cyclic →
  whole-component cuts only) gets +3 on one instance, no harm; no bound
  ever exceeds a known incumbent; detection strict and verified silent on
  all other families; 16/16 hbs_ ctests pass. The B&B never lifts the
  bound past the root closure value (pinned, as with product-prop);
  remaining-gap candidates: node-level re-separation as branching shrinks
  the y/x boxes, and 2-gate segment regions.

## Probing review 2026-07 — pickup list

Findings + fixes are tracked in the session review (2026-07-16); the "shady"
defects and probe-level efficiency items are being fixed directly. The items
below are the FUTURE ideas the review surfaced, parked here to pick up later.

- [ ] **Root lower bound harvested from probe passes (free).** Each pair eval
  already computes valid lower bounds `zA` (force λ=0) and `zB` (force s=0)
  over the improving set; every improving solution takes one side, so
  `opt(improving) ≥ min(zA, zB)` and the pass-wide `max` over pairs is a
  valid `lower_bound` lift (refutation = the special case `min ≥ cutoff`).
  Today the pass discards this. Delivery: track the running max in
  `probePass`, hand it to the main thread with the queued fixings (bg) or
  apply directly (serial). Helps exactly the instances where probing decides
  nothing but both sides price above the LP bound.

- [ ] **Dual-proof global cuts from refuted probe LPs.** A refuted side's LP
  ends kInfeasible (Farkas ray) or dual-feasible ≥ cutoff (objective-bound
  certificate); either yields a cutoff-valid globally valid cut over many
  columns — strictly more than the single fixing we currently keep. These are
  derived at the ROOT domain, so the subtree-local dual-proof leak that bit
  the B&B completeness work does not apply. Deliver at the bg sync barrier
  into the cut pool (propagate=false to keep bg-domain detachment clean).

- [ ] **Parallel probe sweep fan-out.** Partition `complementarityProbeOrder()`
  across 2–3 side threads, each with a private detached domain + LP copy and
  the shared fixing queue. Order-independence of decisions (the removed
  slice-fan-out's validity argument) covers correctness. Blocked on the
  pool-detachment fix landing first (it multiplies the shared-pool exposure
  otherwise). Ranked THE top remaining probe-wall lever (the "HPR" lever
  once listed beside it was retired 2026-07-17: its intent was never
  recorded, and the first-crossing + DECPROP wins shrank the per-LP pie it
  presumably targeted).

- [ ] **Promote the depth-2 diagnostic to no-good propagation.** The
  irreducible 2-conflicts (`bad2` in `complementarityProbeDepth2Diag`) are
  valid pair-side no-goods: "side a AND side b jointly infeasible under
  cutoff". Cheapest consumption: a tiny propagator (side a taken → side b's
  opposite forced) or branching hints; the diagnostic already tells us
  per-instance whether any exist before we spend anything.

- [ ] **Pseudocost-ordered mid-search probe re-fires.** Static
  |root-LP-value| order goes stale once the tree has history; reorder
  re-probes by accumulated pseudocosts (revisit-probing note, the one
  transferable idea from HiGHS native probing).

- [ ] **HEkk probe-resolve levers** (phase 2 of the review, in flight):
  (a) extend the fresh-dual reuse guard into `HEkkDual`'s first `rebuild()`
  (skips one O(nnz) BTRAN+PRICE per eval — largest avoidable fixed cost);
  (b) denser exact objective-bound check near the cutoff (overshoot today is
  up to ~1/row_ap_density pivots per refuted side); (c) single-bound-change
  fast entry — suppress cost perturbation via the near_optimal path and seed
  the one created infeasibility; (d) kill per-resolve option-name scans
  (time_limit/solver get-set dance ≈ 5 linear scans over ~130 records);
  (e) partial pricing on the probe LP.

- [ ] **Serial-probe-first at j>=2 (follow-up to the 2026-07 LP levers).** The
  objective-bound first-crossing check (HBS_EKK_OBJBOUND_FIRSTCHECK) collapsed
  the xuLarge800-2 serial probe pass from 212s/9 fixings (every degenerate
  forced solve ground to the 1000-iter cap) to 21.5s/274 fixings, and -j1
  solves it in ~102s. At -j2 the levers cut node-LP time too, so the tree now
  OUTRUNS the bg probe's streamed cascade: 2/3 reps time out (vs ~105s
  levers-off or old lib) while HIGHS_COMPL_PROBE_SERIAL=1 -j2 solves it
  deterministically in ~104s. Candidate: run the (now-cheap) serial pass
  before starting the tree at j>=2, then hand off to the bg probe — but
  MEASURE xuLarge1000-1 first (its serial pass was a 128s net loss pre-lever;
  if the lever collapses it the same way, serial-first wins across the xu
  family; if not, gate by pass-progress).

  Addendum (timestamped diagnosis, xuLarge800-2 j2): the bg cascade itself is
  NOT the bottleneck -- it completes by ~52-57s (22.8s sweep, serial-grade even
  sharing cores) in solved AND timeout reps. Two latencies dominate instead:
  (i) the ~30s un-fixed root window (root = 13.2s separation + 5.2s heuristics
  + 3.7s presolve; heuristics are load-bearing -- PADM's incumbent is the
  probe's cutoff), during which the tree opens a stale-bound frontier whose
  cleanup is O(frontier) LP re-solves plus incumbent-discovery luck; and
  (ii) fixings stream into the queue within seconds but LAND only at sync
  barriers, ~11-14s apart at j2 (plunge length ~100 nodes x ~0.1s) -- first
  chunk applied 8.7s after probe start. So: serial-first kills (i); more
  frequent drains (or shorter plunges while a bg sweep is active) kill (ii)
  and also help the mid-search cutoff-re-armed sweeps.

  Status 2026-07-17: PARKED as-is by decision -- the j2-slower-than-j1 effect
  is confirmed on one instance (xuLarge800-2; xuLarge1000-1 unmeasured
  post-lever) and HIGHS_COMPL_PROBE_SERIAL=1 is the per-run mitigation.
  Revisit with the systematic j1-vs-j2 comparison; the addendum above lists
  the signals to collect (un-fixed window, drain cadence, incumbent timing).

- [ ] **Cut-extended PADM improve-mode (parked experiment).** The root
  heuristics never see the separation cuts (verified: nothing under
  bilevel/padm or bilevel/core reads the cut pool); rounding/PADM only
  inherit cut information through the starting point/duals. Feeding the
  pool's cuts into PADM improve-mode rounds is sound (globally valid cuts
  restrict to valid block constraints) and piggybacks on the existing
  objective-cut + elastic machinery. NOT worth it on xu/interdiction
  (incumbent channel saturated: PADM lands within 0.14% on xu800-2);
  target the stuck-incumbent families instead: A/B on rndgraph/tree at
  short TL, metric = root incumbent at 3s + downstream tree size. Skip
  greedy (exact follower LP, wrong space) and FJ (cuts auto-satisfied at
  its targets; guidance value unclear, row cost real).

  Pickup-list status 2026-07-17: root-LB harvest and dual-proof harvest are
  BUILT (commit "probe by-products", HBS_PROBE_ROOTLB / HBS_PROBE_DUALPROOF
  default on). Measured: neutral on the solved canaries -- on dense KKT the
  infinite dual bounds decline every proof globalization and the harvested
  LB equals the root LP bound (structural, expected); active on the
  row-pair family (bmilplib_410_8: 150 proofs -> 150 tightenings, LB =
  optimum) and positive-leaning on tree-50 at 60s (incumbent 28 vs 31,
  single rep). The proofs' reach grows wherever finite dual bounds exist --
  re-test after any finite-lambda-bounds work (the interdiction lever from
  the pair-release notes).

  Investigation 2026-07-17 (depth-2 / re-fire order / xu leftovers):
  * depth-2 no-good promotion: NO-GO. Measured with HBS_PROBE_DEPTH2=40 +
    DEPTH3=25: interdiction55-10, K5030, tree-50 have ZERO 2- or 3-conflicts
    (0/780 doubles, 0/2300 triples, across every restart; tree's full-commit
    ceiling sits exactly at the stratcuts root closure 17.91). Conflicts are
    abundant only on xu600 (246/780) and bmilplib_410_8 (397-724/780) --
    families the single-side cascade already crushes. Keep the diagnostic;
    revisit only if some family shows doubles-without-singles (general30-*
    untested).
  * budget-bite pass1 / iter-cap / redcost pre-screen: OBSOLETE. xu1000-1
    post-lever: probe ON 148.5s/95 nodes (pass 44.1s, 349 fixings) vs OFF
    233.1s/893 nodes -- the pre-lever net-loss case is gone.
  * NEW: probe-pass "other" overhead = 53% of pass wall on xu (23.2s/44.1s
    on xu1000, 12.6s/22.8s on xu800; LP only 47%, prop 0%). Candidates:
    dom.changeBound/backtrack incremental row-activity updates over dense
    KKT columns (2 forces + backtracks per pair eval), flushDomain changed-
    col scans, applyDecision propagation. Profile before optimizing.
  * re-fire ordering: build Z-HISTORY ordering instead of branching
    pseudocosts (racy for the bg thread, and pseudocost variants measured
    negative for branching): store per-pair best z of the last sweep
    (thread-private), re-sweep in descending-z order and screen out pairs
    far below the cutoff unless never evaluated. Targets measured re-sweep
    waste (xu800 follow-up sweeps: 588 evals/11 finds, then 252/0 twice).

  Resolution (same day, commit 59525b896): the 53% "other" was
  applyDecision's per-decision global propagate() -- HBS_PROBE_DECPROP=8
  batches it with the cascade measurably unchanged (349/349 and 274/274
  fixings; xu1000 pass 45.0->24.5s, total 155.6->135.0s; xu800 pass
  22.8->13.0s). Z-history re-sweep ordering (HBS_PROBE_ZORDER) is in but
  measured ~nil on current canaries (re-sweeps rescan a small remainder
  without tripping the stall-abort; row tail untouched) -- kept as free
  front-loading; the z-screen was NOT built.

  RESOLVED (2026-07-17, commit 650e5bafd): the j1-vs-j2 comparison ran (14
  instances, all families, 2 reps on nondeterministic configs) and
  SERIAL-FIRST is now the default at every thread count -- bg-only probing
  inflated the tree on every probe-decisive instance and the blocking-pass
  cost that once justified it collapsed under first-crossing + DECPROP.
  The bg side-probe then owned the mid-search re-sweeps (removed
  2026-09-29 with the whole side-probe, measured neutral). Consequence for the parallel sweep: its
  target is now the (blocking) serial pass, 13-25s on xu -- 2-3 workers
  would cut root blocking to ~5-10s, and the early-start-inside-root-eval
  idea remains the complementary lever for hiding the rest.

  Parallel sweep RESOLVED (2026-07-17, commit 39b5db459): built as the
  decision-bus fan-out (HIGHS_COMPL_PROBE_PAR).  Its 2026-07-17 "no wall
  gain, bandwidth-bound" verdict measured a defect: the fan-out sliced only
  the column pairs, and on xu / interKP / bmilplib every refutation is a
  row pin, so worker 0 did the whole job.  FIXED 2026-09-22 (3947ac829a,
  024cc31991): ~2x on 4 workers for small-LP families, identical
  decisions; xu (1.8M-nz LP) really is bandwidth-bound and gains ~5 %.
  Still default OFF pending a 434 sweep (docs/compl_probe.md).
  Related parked option: Gurobi-style concurrent root-LP algorithm racing
  -- not built, the KKT root LP is only ~1.5s (separation + probe dominate).

---

# Migrated from source comments (2026-08-14)

# Staged: still-actionable items from deleted @todo comments

Collected while deleting the stale `@todo think about it` cluster
(model_builder.hpp, padm files, data/). Vague "can this be improved?!"
markers were dropped without record; the items below are the ones still
actionable.

- model_sanity_checker.hpp: nothing checks that the quadratic matrix Gl is
  definite; add a definiteness check (or an explicit refusal) somewhere in
  the sanity checker.
- model_builder.hpp (~line 1144): extracting all columns of C builds a
  per-column index vector by hand; a column-view accessor on SparseMatrix
  would serve every such call site.
- padm_heuristic.hpp (~line 175, initial 2nd-problem start): possibly solve
  the extended HPR for a better starting point. Trade-off recorded in the
  original comment: on heavy instances where the HPR is already hard, the
  algorithm would get stuck on the initial solve.
- padm_reformulation.hpp (~line 503, update_1st quadratic objective):
  could add only the difference -(mu - mu_last) 0.5 y Gl y instead of
  rewriting the full quadratic term; no performance issue observed so far.
- padm_reformulation.hpp (~line 606, update_2nd): the quadratic objective
  only needs to be set once and could move out of the per-iteration
  update; must still happen after the initial feasible point exists (else
  possibly unbounded).
- padm_reformulation.hpp (scalar algorithmic data block): move the
  algorithmic scalars (strong_duality_error_, objective values) from the
  reformulation to the heuristic class; they are algorithmic data, not
  model data.
- data/sparse_vector.hpp + sparse_matrix.hpp + variable_vector.hpp: minor
  API-naming inconsistencies flagged by TK (`set_` prefix, `_at_pos`
  suffix, missing doc) -- fold into any future data-layer cleanup.
# Staged from kkt_reformulation.hpp -> todo.md

## SD coverage gate: revisit if overestimators ever become dynamic (from kkt_reformulation.hpp, first_uncovered_sd_link)

The gate answers "is there a facet AT BUILD TIME". If a later change tightens or adds overestimators during the search -- from node-local bounds, a re-derived corner, an incumbent-driven bound -- then a link that is uncovered at the root may become covered later, and refusing the block up front would forfeit that. The gate would then have to become "could this link EVER be covered", or the block would have to be installable lazily. Nothing today does this: -R's block is static.
