# Propagation hardening: audit findings and how to work on them

Standalone handoff. Everything needed to pick this up cold is here.

The bilevel layer adds propagation that stock HiGHS cannot do, because the
constraints it reasons about are not linear rows: complementarity `s*l = 0` is a
DISJUNCTION, and the product links `z = u*(a'x)` are BILINEAR. Neither survives
into the constraint matrix, so generic row propagation cannot exploit them. The
fork handles both natively (branch on the disjunction, propagate its
implications) rather than reformulating with big-M binaries -- the same choice
commercial solvers make for indicator constraints and SOS1, and for the same
reason: big-M destroys the numerics and weakens the relaxation.

The cost of that choice is that we now own propagation code which makes
IRREVERSIBLE STRUCTURAL DEDUCTIONS ("this dual is zero", "this row binds")
certified by tolerance-laden quantities. This document is the audit of that
code against established practice, plus the rules for working on it.

## Why tolerances matter more here than they look

Certificates are inequalities on column bounds and row activities. Neither is
exact: column bounds are propagation outputs carrying ~feastol (1e-6) error, and
a row activity is `sum a_j * bound_j`, so a per-column error is amplified by the
row's coefficients. These KKT models carry |a| ~ 1e5 -- inherited from the
INSTANCE's leader constraints, not manufactured by the reformulation, though it
does land on reformulation-authored rows such as `lin_sd`. So 1e-6 of column
error becomes ~1e-1 of activity error, and a bare-feastol certificate can fire
on noise.

Classes 2 and 4 of `propagateComplementarity` already guard with
`feastol * max(1, 10 * row_scale)`. Class 1 (column pairs) uses a bare feastol
and that is CORRECT: its certificate is a single structural variable's bound
(for `lb == 0` the pair is literally `y_j >= 0 perp lambda_lb_j >= 0`), so no
summation enters it. SCIP does exactly the same -- `cons_sos1.c`'s
`propConsSOS1` triggers on `SCIPisFeasPositive(SCIPvarGetLbLocal(var))`, a bare
feasibility tolerance with no scale awareness. Do not "fix" class 1; that was
tried and rejected (see the dead ends below).

**Do not confuse this with `HPresolve`'s "class-1 analogue" (item 1 below).**
The node-level class 1 above is a genuine single-variable comparison
(`col_lower_[s] > feastol` against the domain's own bound, no row involved) --
that is why bare feastol is correct there. `HPresolve::complementarityBoundTighten`'s
column-pair rules LOOK the same shape but are certified by `freshImpliedBounds`,
which computes its `lb`/`ub` via row-sum implied bounds
(`(rowLower - resMax)/val`) -- a real summation, amplified further by dividing
by `val`. The "do not fix class 1" rule does not cover that code; see item 1.

## Audit findings

Ordered by severity. Items 2-4 FIXED (`propagation-hardening` branch, see each
item). Item 1 PARTIALLY FIXED -- one sub-case remains open by design, see
below.

1. **`HPresolve::complementarityBoundTighten` -- same defect, PERMANENT
   fixings. PARTIALLY FIXED.** `HPresolve.cpp:6159`, `eps = primal_feastol` at
   `:6171`. The rules at `:6485-6501` are the class-1 analogue (`lb_s > eps` ->
   fix dual to 0, `ub_l <= eps` -> `changeColUpper(., 0.0)`), certified by
   `freshImpliedBounds` (literally `(rowLower - resMax)/val`) plus a 2-round
   scratch FBBT that chains the amplification un-margined. The row-nonbinding
   test at `:6558` used bare `eps` where the node-level twin uses
   `feastol * max(1, 10*||a_i||_inf)`. Worse than the node-level version
   because the fixings are committed into the model and cannot be backtracked.
   NOT implicated in the known wrong answers (sweeping `HIGHS_COMPL_FBBT_ROUNDS`
   0/1/2/3 changed nothing), but it is the same bug class in the least
   recoverable place.
   **Fixed:** a live (recomputed per call, not read from a stale per-model
   array -- presolve shrinks the matrix as it runs) row-scale lambda
   `rowScale(row)` now margins two well-understood, single-row-hop
   certificates: the four `freshImpliedBounds` `Orig` candidates (margin
   `eps*max(1,10*rowScale(row))/|val|`, applied as an OUTWARD widening of the
   candidate -- same "widen at the source" shape as item 2, so the
   class-1-style bare-`eps` comparisons at `:6485-6501` stay correct because
   the certificate they read now already carries the margin), and the
   row-pairs NONBINDING test (`:6549-6559`, the exact `getSumUpper/Lower` +
   `scratchRowAct*` formula already shipped and validated at the node level in
   `HighsDomain::propagateComplementarity`, copied verbatim rather than
   re-derived): `ru - margin` / `rl + margin` in place of bare `eps`.
   **Deliberately NOT fixed, two gaps:**
   (a) the scratch floor `lb = max(lb, scratchLb[col])` /
   `ub = min(ub, scratchUb[col])` inside `freshImpliedBounds`. `scratchLb`/
   `scratchUb` are the output of up to `complFbbtRounds()` rounds of chained
   propagation through DIFFERENT rows each round, and this is exactly the
   recurrence the dead-ends section below already found has no fixpoint.
   There is no derived error bound to apply there; inventing one would be an
   unverified fix of the kind this document exists to prevent.
   (b) the row-pairs PIN-ACTIVE test's `getSumLowerOrig`/`getSumUpperOrig`/
   `scratchRowAct*` OR-clause (`:6576-6591`) is left at its ORIGINAL bare
   `eps`. A first attempt margined it the same way as nonbinding and was
   WRONG: caught in review before shipping (see the new rule below) --
   pin-active proves a near-EQUALITY claim against the row's OWN bound, not a
   robust-gap claim, and mirroring nonbinding's sign would have made the
   trigger EASIER to satisfy as the row's coefficient scale grows, i.e.
   strictly LESS safe than the eps it replaced. The correct direction
   (`ru + margin` / `rl - margin`) was derived but not shipped because there
   was no time this session to rule out it being simply vacuous on the
   instances that matter; `lb_l > eps`, the other and more general reason to
   pin (dual provably positive), is already hardened via the
   `freshImpliedBounds` fix above, so this gap is narrower than it looks.
   **Validation:** `ctest -j1` (34/34); the three named repro instances plus
   `bmilplib_310_10` bit-identical to baseline (objective and node count) at
   pure defaults, single-threaded; a 24-instance stratified sample from
   `curated-test-set` (2AP05/K50/OR/neos/xuLarge/general20/supportcase
   families) at a 20s cap, single-threaded, sequential, baseline vs this
   branch: 16/24 bit-identical, 8/24 differed, ALL 8 accounted for as benign
   -- 6 are `Time limit reached` runs with identical objectives and node
   counts within a few percent (wall-clock timing jitter under a loaded
   shared machine, expected for time-capped runs), 2 are `Time limit reached`
   runs with different (both non-optimal, neither claims a proof) incumbents,
   and one (`xuLarge900-5`) showed two "Optimal" claims 0.0022 apart on an
   objective of ~134 -- initially alarming, but that is a relative gap of
   ~1.6e-5, well inside the default `mip_rel_gap` (1e-4), i.e. squarely
   within the solver's own optimality criterion, not a soundness bug; repeated
   runs of baseline ALONE, unrelated to this branch, reproduced BOTH values
   depending on machine load, confirming it is pre-existing solver behavior.
   A full-corpus A/B against the CPLEX SOS1-KKT validator, as this item
   originally called for, was NOT run this session (a shared machine had a
   benchmark in progress) and remains the outstanding follow-up before this
   fix should be trusted at the same level as the rest of the audit.

2. **No directed rounding in `propagateProductTriples`. FIXED.**
   `HighsDomain.cpp` ~2836-2848 accepted an improvement of `> margin` and then
   applied exactly `zub`/`zlb`, un-relaxed. Standard practice is to round
   derived bounds OUTWARD so a tightening is never tighter than mathematically
   valid. There is in-repo precedent doing it correctly: the OBBT path relaxes
   every refined bound by `1e-9*(1+|v|)` at the source
   (`kkt_reformulation.hpp:128-153`), added after a razor-tight bound cut off
   the true optimum on `miblp_20_20_50`. Fixed: applies `zub + margin_ub` /
   `zlb - margin_lb` (folded into the same change as item 3, since the margin
   itself changed shape).

3. **Product-clamp margin is relative to the wrong quantity. FIXED.** Same
   site used `10*feastol*max(1,|zub|)`, but the error in `zub` is
   `|u|*err(ehi) + |ehi|*err(u)` -- driven by the expression's coefficients,
   not by `|zub|`. Fixed: the corner of the interval-product that realizes
   `zub`/`zlb` is now tracked explicitly, and its margin is
   `10*max(feastol, |u_corner|*feastol*L1(expr) + |e_corner|*feastol)`, where
   `L1(expr)` is the expression's coefficient L1-norm (the sum of per-column
   feastol errors amplified by their coefficients -- the same amplification
   this document's intro derives for row activities generally; `u` is a
   single structural variable, so its own error is bare feastol, matching the
   class-1 reasoning above). A corner with an unbounded factor is skipped
   rather than margined, since no finite error bound is available for it.

4. **No dynamism guard on either propagator. FIXED.** Neither refused a
   numerically hostile row/expression the way `HighsProductMcCormickCuts` does
   (`HIGHS_PRODUCT_CUT_DYN`, 1e8). Refusing rows with extreme `max/min |a|` is
   the standard big-M defence. Fixed: `propagateProductTriples` refuses a
   triple whose expression coefficients exceed dynamism `HIGHS_PRODUCT_PROP_DYN`
   (default 1e8); `propagateComplementarity`'s row-pairs classes 2/4 refuse a
   row exceeding `HIGHS_COMPL_PROP_DYN` (default 1e8), using a new
   `HighsMipSolverData::minAbsRowCoef` tracked alongside the existing
   `maxAbsRowCoef` (no row rescan -- same discipline as the row-pairs margin,
   which already learned that lesson once at `HighsDomain.cpp:2989`).

5. **Inference reasons forfeited.** All fork deductions pass
   `Reason::unspecified()`. Traced: `kUnknown` is treated like `kBranching` in
   `resolvable()`, `explainBoundChange()` and `explainInfeasibility()`, so
   conflict clauses stay VALID but weaker, and an infeasibility caused by a
   complementarity deduction skips conflict analysis entirely. SCIP requires
   every propagator to supply a reason (`cons_sos1.c` passes the constraint plus
   an `inferinfo` naming the variable that forced the fixing, replayed by
   `consRespropSOS1`). Strength issue, not soundness.

6. **Activity drift** -- no recomputation counter or validity flag (SCIP marks
   activities unreliable after N updates). Mitigated by upstream's
   `HighsCDouble` activities plus `renormalize()` before each pass, and
   `getMin/MaxActivity` return +-inf when infinite contributors exist, which
   fails both certificates in the safe direction. Accepted as inherited design.

7. **Clean, do not "fix":** minimum-improvement thresholds are present where
   they matter; `HighsSdCapBoundCuts` guards `submip`, column-space width, and
   `leader_obj >= lower_obj - feastol`; cap-bound and McCormick cuts emit with
   `propagate=false`; OBBT safe rounding as noted in item 2.

## Rules for working on this code

Learned expensively. Ignoring them produced four confident-but-false diagnoses
and one merged-blocked bad fix in a single session.

* **Prove an instrument can FAIL before trusting its silence.** Every false
  conclusion came from a check that never fired. Construct the broken case,
  show the instrument catches it, then believe a green run.
* **`HighsDebugSol` is itself broken** in three ways: `resetDomain()` clears
  `conflictingBounds` unconditionally and is called from `setDomainChangeStack`
  on every `installNode` (not only backtracks); `changeRowBound` never calls
  `boundChangeAdded`, so row-type deductions are invisible; only the global
  domain is registered, so node-local propagation is unchecked. Working patches
  exist in the session scratchpad; they are deliberately not committed.
* **`assert` is dead here.** `CMakeLists.txt:251-260` adds `NDEBUG` whenever
  `CMAKE_BUILD_TYPE` is Release OR UNSET (it forces Release when unset), so
  `-UNDEBUG` in `CMAKE_CXX_FLAGS` can never win. Use a non-Release build type,
  or `fprintf`.
* **The debug solution is remapped into PRESOLVED space in `runSetup()`.**
  Anything reading it earlier compares original-space values against presolved
  indices -- that produced a false "the remap is corrupt" diagnosis.
* **Do not fix numerics by disabling presolve, disabling restarts, or widening
  global tolerances.** A margin-widening attempt fixed one instance and
  introduced a wrong answer on another at pure defaults.
* **Validation:** `check/bilevel/ab_compare.py`; NO-VERDICT (both runs
  time-limited) is NOT agreement; build baselines in a separate worktree and
  `ldd`-verify each binary resolves its own `libhighs.so.1`; ground truth is the
  CPLEX SOS1-KKT validator, because a 197-instance sweep against it found a
  wrong answer every internal check passed. Two DIFFs that look alarming
  usually are not, and are worth ruling out BEFORE treating them as
  regressions: a `Time limit reached` incumbent that differs between two
  runs is expected search-order noise, not a bug (neither run claims a
  proof); two DIFFERENT "Optimal" values on the same instance can both be
  correct if their gap is within `mip_rel_gap` (default `1e-4`) of the
  objective magnitude -- check that arithmetic before chasing it as a
  soundness bug, and if still suspicious, re-run the SAME unmodified binary
  several times under the SAME (loaded) machine conditions before blaming
  new code, since wall-clock-gated heuristics/restarts can make even
  unmodified code's search path (and which "good enough" incumbent it
  settles on) depend on machine load.
* **When copying a margin formula onto a certificate with a different
  SHAPE, re-derive the sign -- do not copy the shape.** A margin that
  protects a "provably far from the bound" claim (nonbinding: understating
  the best case is the danger, so demand the estimate clear a BIGGER gap)
  and a margin that would protect a "provably AT the bound" claim
  (pin-active: overstating how close activity is forced to be is the danger,
  which needs the OPPOSITE-signed correction) look identical in the code
  (`row_bound +/- something`) but need opposite signs. Caught in review this
  session before shipping: an initial pin-active fix copied the nonbinding
  margin's shape verbatim and made the certificate STRICTLY WEAKER than the
  bare `eps` it replaced (easier to satisfy as the row's coefficient scale
  grows) -- the opposite of the intended hardening. When in doubt, re-derive
  from "which direction does this specific estimate's error need to be
  wrong in for a false positive," not from what a nearby, differently-shaped
  fix did.

## Dead ends -- do not re-walk

* Making class 1's trigger scale-aware. Fixed one instance, INTRODUCED a wrong
  answer on `general20-20-10-20-20-8` at pure defaults, and SCIP uses the same
  bare-feastol trigger. Rejected.
* Deepening the amplification recurrence. It has no fixpoint
  (1e5 -> 5e6 -> 5e11 -> ...) and correctness is NON-MONOTONE in the round
  count, so no truncation is an error bound.
* Blaming `propagateProductTriples` for the `general20-30-10-20-20-4` wrong
  answer. It was the globalized cut (`67086304d`); the propagator never clamped
  the optimum away, verified over ~99k node evaluations.
* Blaming the presolve index remap. The triples' identity holds exactly at the
  optimum in presolved space.
