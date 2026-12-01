# Separation model presolve

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

> **STATUS 2026-09: EVERYTHING below is HISTORICAL -- the separation models
> are DELETED.**  `separation_model_`, `sep_dual_model_`, `optimize_over`,
> `setup_separation_model`, `build_separation_model_into`,
> `presolve_sep_model`, `remap_form` and the stored affine maps
> (`sep_primal_amap_` / `sep_dual_amap_`) are gone, together with
> their environment switches (separation-model presolve, the duplicate-column
> merge, the VI timing print, box-bound corners, the OBBT margin) and the
> fork's `presolve_no_duplicate_col_merge` HiGHS option (nothing else ever set
> it).  The fork's `presolve_rule_off_allow_all` HiGHS option, which item 2
> below used, was removed later for the same reason.
>
> They existed to solve OBBT bound LPs for the SD overestimator corners.
> Box-bound corners -- reading those corners straight off the committed
> column box, zero LPs -- became the default in 2026-08 and beat the sweep on
> every axis including SOUNDNESS (the sweep proved an INVALID optimum on
> general30-30-30-20-20-9).  After that flip, every `optimize_over` call site
> was either inside the lazy SD path or short-circuited by `r_box_bounds()`,
> so on a default run ZERO bound LPs were solved and no separation model was
> even built.  MEASURED before removal: temporary entry counters recorded
> zero entries into `optimize_over` and `setup_separation_model` on nine
> default runs and across the whole 207-test ctest suite -- and zero even
> under `-X`, since the box-bound gate sat above every call site.
>
> The corner reading survives as `cix_box_bounds` +
> `first_oes_cix_plus_pass` (now unconditional and LP-free) in
> `kkt_reformulation.h`.  The miblp_20_20_50 margin incident recorded below
> is worth keeping for its lesson -- a razor-tight LP bound published as a
> RIGOROUS bound is unsound -- even though the code that learned it is gone.

# Staged from kkt_reformulation.h -> separation_model_presolve.md

## OBBT refine margin and the miblp_20_20_50 incident (HISTORICAL -- SdExprBoundRefiner and its margin switch deleted 2026-09; the lesson is kept, the knob is gone)

The SD McCormick overestimator facets are built from the refined OBBT bounds and are exactly tight at the true optimum on some instances. A razor-tight exact OBBT optimum can then be invalidated by a ~1e-15 perturbation (e.g. an -march FMA, or just a different LP tolerance), so the cut cuts OFF the true optimum -- unsound: miblp_20_20_50 returned Optimal at -245.53 versus the true -285.82. The chosen margin 1e-9 is ~1e6x above FP noise and well below feastol (1e-6/1e-7), so it never collides with the cut-firing thresholds. (A margin of 0 used to restore the pre-fix razor-tight behaviour for A/B measurement; the knob no longer exists. The lesson survives its removal: a bound published as RIGOROUS must be rounded outward at the source. Every surviving corner now comes from exact committed column bounds via cix_box_bounds rather than an LP optimum, so there is nothing left to margin -- but any future path that publishes an LP-derived bound needs one again.)

## Objective-independent separation-model presolve (HISTORICAL -- presolve_sep_model deleted 2026-09)

optimize_over re-solves the reduced model with a different directional objective on every call, so any presolve reduction that depends on the objective is valid only for the objective presolve saw; a column fixed or bounded on objective grounds gives a wrong (too-tight) bound and hence a McCormick cut that removes the true optimum (observed: miblp_20_20_50 -> -245.53 vs true -285.82). Two complementary guards:

1. Zero the objective: HiGHS presolve keys most objective-dependent decisions off cost DIFFERENCES (spread across ~20 col_cost_-reading functions), so a zero cost neutralizes them all without enumerating them. Objective-driven rules that can be switched off are additionally switched off, belt-and-suspenders.
2. The handful of always-on rules that fire objective-dependently even at zero/equal cost via a purely structural condition -- EmptyCol (fixes a free empty column to a bound; the leader-only LL-row lambda bug) and DominatedCol -- are what zeroing cannot neutralize. They are disabled via `presolve_rule_off_allow_all` (our HiGHS extension that lets the mask reach the always-on block). Keeping the columns live preserves their true bounds (no lost tightening, unlike a consumer-side poison of the affine map).

## ParallelRowsAndCols dup-col poisoning post-mortem (HISTORICAL -- presolve_sep_model deleted 2026-09)

The `presolve_no_duplicate_col_merge` option switches off only the duplicate-COLUMN merge; the rest of the ParallelRowsAndCols rule still fires and produces a reduced model whose affine map returns a WRONG value for a directional re-objective -- not a detectable failure that would unwind to no_bound, but a plausible-looking number. Measured on inter-fire tree-25 under -R: min lambda_p came back as 19 (and 2, and 1) on rows whose true minimum is 0. OE1 is the McCormick facet from (lambda - lambda_lo)(u - u_hi) <= 0, so a lambda_lo above the true minimum makes the facet INVALID and it cuts off feasible points: with the dual columns carrying finite upper bounds this turned a solve with known optimum 13 into a spurious "Infeasible". Without those bounds the same corruption is still present, just smaller (3 of 24 rows got lambda_lo = 1 instead of 0), i.e. -R had been building a few invalid facets on this family all along -- it simply happened not to remove the optimum. Turning the whole rule off restores bit-exact agreement with the un-presolved path on all 24 rows. An environment switch that re-enabled the merge restored the old behaviour for A/B.

## Duplicate-column merge disable: measurements (HISTORICAL -- presolve_sep_model deleted 2026-09)

A merged parallel column cannot recover its directional objective through the affine map, so optimize_over() reports no_bound and the corresponding overestimator facet is silently dropped. Dropped facets renumber the cut pool and steer B&B into a different (and on near-degenerate instances, much larger) tree. With the merge off the separation models yield BIT-IDENTICAL cuts to the un-presolved path while keeping the rest of presolve's OBBT speedup (~10-20% on separation-heavy xuLarge under -R).

## Why two separation models, not one (HISTORICAL -- both models deleted 2026-09)

The overestimator bound LPs (optimize_over) differ only in the objective, and every objective lives entirely in ONE block: Cix bounds in the primal (HPR) block, lambda bounds in the dual block. The blocks are independent polyhedra, so a combined model makes the simplex wander the objective-free block's degenerate subspace -- observed: 2-5 s per 400-column bound LP, ~130 s of -R construction on bmilplib_110_10. Recipe as for the hpr model: presolve off (a re-presolve per objective swap discards the warm basis) and primal simplex, whose hot start survives objective flips.

## Separation-model build profiling (HISTORICAL -- build_separation_model_into deleted 2026-09)

The builder carries the original variable types, so on (mixed-)integer instances every bound "LP" was silently a full MIP solve (1-4 s each on bmilplib_110_10) until integrality was relaxed. The per-column vtype setter is O(num_col) inside HiGHS; the per-column loop was THE sampled hotspot of the 400+ s supportcase19_0_100 build (O(num_col^2) over 1.43M columns) -- hence one batched range call.

## first_oes bound-LP bottleneck profile (HISTORICAL -- first_oes_cix_plus_pass is now LP-free)

The max(C_i x) pass is the measured bottleneck of the -R root-VI construction on row-heavy, near-all-lower-level instances. Confirmed via the VI timing print: ~4.6 ms per solve, essentially unrelated to how sparse the per-row objective is -- so the optimize_over sparse-cost-vector fix does not touch this cost; only fewer, or parallel, solves do.
