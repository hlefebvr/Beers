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

## Audit findings

Ordered by severity. Items 1-3 are open.

1. **`HPresolve::complementarityBoundTighten` -- same defect, PERMANENT
   fixings.** `HPresolve.cpp:6159`, `eps = primal_feastol` at `:6171`. The rules
   at `:6485-6501` are the class-1 analogue (`lb_s > eps` -> fix dual to 0,
   `ub_l <= eps` -> `changeColUpper(., 0.0)`), certified by `freshImpliedBounds`
   (literally `(rowLower - resMax)/val`) plus a 2-round scratch FBBT that chains
   the amplification un-margined. The row-nonbinding test at `:6558` uses bare
   `eps` where the node-level twin uses `feastol * max(1, 10*||a_i||_inf)`.
   Worse than the node-level version because the fixings are committed into the
   model and cannot be backtracked. NOT implicated in the known wrong answers
   (sweeping `HIGHS_COMPL_FBBT_ROUNDS` 0/1/2/3 changed nothing), but it is the
   same bug class in the least recoverable place. Needs its own amplification
   over the live (shrinking) presolve matrix plus a full-corpus A/B, since
   presolve strength drives everything downstream.

2. **No directed rounding in `propagateProductTriples`.** `HighsDomain.cpp`
   ~2836-2848 accepts an improvement of `> margin` and then applies exactly
   `zub`/`zlb`, un-relaxed. Standard practice is to round derived bounds OUTWARD
   so a tightening is never tighter than mathematically valid. There is in-repo
   precedent doing it correctly: the OBBT path relaxes every refined bound by
   `1e-9*(1+|v|)` at the source (`kkt_reformulation.hpp:128-153`), added after a
   razor-tight bound cut off the true optimum on `miblp_20_20_50`. Fix is one
   line each: apply `zub + margin_ub` / `zlb - margin_lb`.

3. **Product-clamp margin is relative to the wrong quantity.** Same site uses
   `10*feastol*max(1,|zub|)`, but the error in `zub` is
   `|u|*err(ehi) + |ehi|*err(u)` -- driven by the expression's coefficients, not
   by `|zub|`. Mitigated only by the propagator being default-off.

4. **No dynamism guard on either propagator.** Neither refuses a numerically
   hostile row/expression the way `HighsProductMcCormickCuts` does
   (`HIGHS_PRODUCT_CUT_DYN`, 1e8). Refusing rows with extreme `max/min |a|` is
   the standard big-M defence.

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
  wrong answer every internal check passed.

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
