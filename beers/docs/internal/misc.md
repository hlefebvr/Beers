# Misc

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged: misc bug histories and data-layer narratives (from source comments)

## DefaultException must derive from std::exception (from data/default_exception.hpp)

It did not originally, and every defensive `catch (const std::exception&)`
guarding a bilevel call was therefore dead code -- 17 of them in
core/kkt_reformulation.h alone. The visible cost: a PADM node heuristic
whose sub-solve failed threw straight out through the HiGHS MIP callback
and aborted the whole solve (neos-3754480-nidda_0_100, "EXCEPTION IN
HGS_MODEL_OPS::optimize" at 2.4s), even though padm_run_node wraps the call
in exactly such a catch. Anything that catches the concrete type still
matches first, so deriving is additive.

## InstanceData in-class initialisers (from data/instance_data.h, size scalars)

InstanceData has no constructor, and InstanceLoader::result_ is a
stack-allocated InstanceData whose fields the loader fills in-place --
several by ACCUMULATION (`+= 1`) rather than assignment (see
get_linking_vars_information). Without in-class initialisers those counters
accumulate onto indeterminate stack bytes, so their value depends on memory
layout and varies between runs of the same binary. That is not merely a
reproducibility problem: link_num_binary_vars feeds
KktReformulation::leader_binarization_certified(), which gates the SD-exact
reformulation, so a garbage value can silently change which model gets
built.

## Integral-vertex claim vs weighted budgets (from data/instance_data.h, report_structure())

"Leader optimum is at an integral vertex" additionally needs the leader's
OWN budget polytope (box + its cardinality row) to be integral -- a
box-and-cardinality unit-coefficient row (as the gated_network detector
requires), NOT just the zero-sum/coupling check, which says nothing about
the budget row's shape. A weighted-knapsack-style budget (inter-kp,
assignment-interdiction, multidimensional-knapsack-interdiction) also
satisfies zero-sum but has a genuinely fractional LP-relaxed leader optimum
-- printing the integral-vertex claim there would be false, not just
imprecise. Confirmed empirically: an LP-LP solve on those families gives a
real fractional linking-var value at the true (proven) optimum.

## Loader: never remove empty rows in the index-conversion map (from data/instance_loader.h, get_constraint_index_conversion_map())

hgs_remove_constr physically deletes a row and shifts every subsequent
row's index down by one; empty rows used to be removed here as they were
found, which (a) desynced every later hgs_constr_num_nz call in THIS
function from the row it intended to touch once any earlier row had been
removed, and (b) left mps_model_'s physical row layout permanently
misaligned with orig_constraint_idx_to_ordered_constraint_idx_'s
ORIGINAL-index keys for every function running after this one
(constraints() iterates original indices against mps_model_ and looks up
this same map -- both assume original, unshifted indices). Both manifested
downstream as HiGHS "Interval [...] out of range" and
duplicate-column-index errors on addConstrs. Skipping empty rows (rather
than deleting them) is sufficient: constraints() already independently
re-checks num_nz==0 and skips such rows, so they never reach the sparse
A_/B_/C_/D_ matrices or model_builder.

## Loader: two-pass ordered-index assignment (from data/instance_loader.h, same function)

Assigning lower-level ordered indices from the STARTING (pre-reduction)
ul_num_constrs_, as this used to, leaves a gap the size of however many
empty upper-level rows exist -- every lower-level ordered index (and
everything computed from it downstream, e.g. add_linearized_sd_to's
lambda-dual indices) then lands that many positions too high, eventually
colliding with the lambda-lb-dual block. Hence pass 1 counts the final
upper-level total over the whole original range (upper-level rows appear
both before and after a given lower-level row: interleaved gaps plus the
trailing block) before any lower-level index is assigned.

## Remap-live mutation-oracle measurements (HISTORICAL -- the product-triple remap and its `beers_remap_live_product` test were DELETED 2026-09 with the z machinery; the mutation-oracle METHOD is the durable lesson)

The correctness tests cannot cover the product-triple presolve remap. A
wrong remap is silent (a stale index is still IN RANGE and addresses a
different column), and it was MEASURED that corrupting the mapping changes
the search substantially while leaving the objective correct -- 14/14 on
2AP05, 7/7 under the sharp z-only mutation -- because the z columns are
contiguous and interchangeable. So a green objective proves nothing.
check_remap_live.py's node-count-changes assertion is what catches a
silent-disable regression, the failure mode the old
`model_ != orig_model_` guard actually produced; verified to fail when
that bug is reintroduced.

## Wrapper guardrail removal (from beers/app/RunBeers.cpp, main)

Correctness verification (min-based, column- AND row-based pairs, plus a
product-based cross-check) now happens inside the native MIP solver --
HighsMipSolver::cleanupSolve and the "compl. viol." / product-violation
lines in its Solution status report. The wrapper's own guardrail used to
duplicate a WEAKER version of that check (product-only, and blind to
row-based pairs via compl_pairs() -- compl_row_pairs_ was never exposed
there at all), so it was removed rather than kept in parallel.

## Implied-binary concavity derivation (from data/instance_data.h, report_structure())

Implied-binary is the mirror of classic implied-integer: there one detects
integrality is redundant and RELAXES it; here a continuous leader is
provably integral at optimum, so one could ADD integrality. If the UL
constraints hold no follower vars (B empty), the leader enters the
follower only via the RHS (C present), the LL objective has no leader
vars, and the leader objective on the follower (du) is a positive multiple
of the follower objective (dl) [leader minimizes the follower value], then
phi(x) = follower optimal value is concave in x and the leader minimizes
it -> optimum at a leader-polytope vertex; with an integral leader
polytope (box + cardinality) that vertex is integral. Hence a continuous
(-r lp-lp) leader is binary at optimum and the instance is a binary
interdiction, best solved as such (-r mip-lp / enumeration) rather than as
a general LPCC.

## Product-test failure example (from data/solution_checker.hpp, complementarity check)

The former product test |slack * dual| > tol is scale-sensitive in both
directions: a correct optimum with an exactly-zero slack represented at LP
tolerance (~1e-5 on rows with 1e5 coefficients) next to a legitimately
huge dual (~1e6) trips it (observed: general20-20-10-20-20-4 flagged
"Numerical trouble" on CPLEX's correct optimum), while a pair with both
sides ~1e-4 -- which no branching leaf contains -- passes it.
# Misc narrative moved from core presolve source comments

## Dual-redundancy guard history: implied bounds on members (from beers/forked/presolve/HPresolve.cpp, isLowerImpliedForDual/isUpperImpliedForDual)

The explicit member exclusion in isLowerImpliedForDual/isUpperImpliedForDual is
today equivalent to the plain predicates, because changeImplColLower/
changeImplColUpper refuse to record anything for a complementarity member, so
implColLower/implColUpper stay at -+inf and isLower/isUpperImplied already
reduce to the infinite-hard-bound test.  That equivalence is a consequence of
the blanket recording block, not of anything modifyImpliedRowDualBound does:
the moment a future change lets a member carry an implied bound -- as
an experimental switch did, removed after measuring -- the plain predicates
would silently license an unsound dual reduction there.  The exclusion is the
soundness statement; the blanket block is merely why it currently costs
nothing.

## Substituted row side: exposure path and measurement (from beers/forked/presolve/HPresolve.cpp, checkUpdateColImpliedBounds)

Substituting the opposite row side in checkUpdateColImpliedBounds is the LARGER
of the two implied-equation sites: the substituted side flows into
updateColImpliedBounds -> changeImplCol{Upper,Lower} -> implCol{Upper,Lower},
and prepareProbing promotes those to HARD column bounds with no
complementarity guard (changeImplCol* only skips complementarity MEMBER
columns, so every other column is exposed).  Measured on co-100_0_100: ~2.5M
implied-column tightenings derived from a substituted row side, 771 of them
promoted to hard bounds.

## Implied-equation conversion: sibling sites and measurement (from beers/forked/presolve/HPresolve.cpp, rowPresolve)

The implied-equation conversion is exactly the class HPresolve.h documents as
unsound under complementarity ("dual-implied bound tightening") and that
dominatedColumns (~4812), dualFixing/singletonColStuffing (~4982),
removeDependentFreeCols and the non-equation free-column substitution (~3649)
already gate.  This site was missed.

Measured on co-100_0_100: the conversion fires 787 times, 783 of them on rows
whose dual is completely free (ub = inf); gating it preserves 1808 of 2011
complementarity pairs through presolve instead of 1128.

## Row-pair release: post-hoc-check false-alarm history (from beers/forked/presolve/HPresolve.cpp, dropResolvedComplementarityPairs)

Once presolve has finished and a released row is gone from the reduced model,
the release-reason information is unrecoverable -- which is why the post-hoc
check in HighsMipSolverData::remapComplementarityPairs cannot make this call
and used to warn on every equality-pinned release: 305 false alarms on
co-100_0_100, and one on weish10/weish11 where row 16 was legitimately pinned
to [1,1] and then deleted.

## Complementarity-probing productivity budget (from beers/forked/presolve/HPresolve.cpp, complementarityProbing)

Complementarity probing is linear in the pair count with a non-trivial
per-probe cost (each probe cascades through the LP rows).  On instances whose
structure yields nothing it grinds through every pair for zero commits
(eilA101: 131664 probes / 0 commits / 35s) -- the nzBudget and unproductive()
guards never fire because each probe is individually cheap so the nz-budget
barely moves.  Hence the fruitless-streak cap (2000 pairs, `kMaxFruitlessPairs`): productive instances reset it on every commit and are never
truncated, fast/small instances finish long before the cap, and truncating
probing is always sound (it only forgoes optional tightenings).

## removeRow deletion-verdict recording measurement (from beers/forked/presolve/HPresolve.cpp, removeRow)

dropResolvedComplementarityPairs cannot re-derive WHY a complementarity row
was deleted: it runs after a batch of reductions, by which point the row's
bounds no longer describe its state at deletion time.  Measured on
co-100_0_100: re-deriving at release time reported 7 relaxing releases where
zero rows were actually deleted in that state.
# Staged from source comments: misc

## Sub-MIP carry of the SD template: OBSOLETE (2026-09)

> **This section is wrong twice over.**  `HighsLpRelaxation::loadModel` does
> the OPPOSITE of what is claimed -- it calls `lpmodel.bilevel_.clear()`, so
> the template is deliberately NOT carried into the relaxation copy -- and
> `HighsSdProjectedCuts.cpp`, the separator this note and its
> statistics counters belong to, was deleted from the tree by
> origin/bilevel.  Kept only as a record of the question.

The SD template is deliberately carried into sub-MIPs by
HighsLpRelaxation::loadModel -- sound, since the inequality holds at every
bilevel-feasible point of the original model, unlike sd_capbound which needs
a global incumbent.  But whether the carry is WORTH anything was never
measured: the submip_calls/submip_cuts counters (printed by the separator's
statistics switch) existed to answer that.  If they stay zero across families, the carry is dead
weight and the save/restore in loadModel should be deleted.
# Staged from kkt_reformulation.h -> misc.md

## Bound-aware pair encoding vs the historic slack encoding (from kkt_reformulation.h, add_complementarity_pairs)

On supportcase19_0_100 the direct bound-aware pair encoding is 714,549 columns AND 714,549 rows less than the historic slack encoding. The slack encoding was removed once bound pairs reached parity: restarts and cone-cut globalization sound, nonbasic members served by synthetic unit tableau rows.

## sd_exact_gates_pass call-site note (from kkt_reformulation.h, sd_exact_gates_pass)

(`sd_exact_gates_pass` was removed on 2026-12-10 with the override it served; `consensus()` is first read in `register_dual_bound_sources`, still after the HPR's primal columns exist.)

The predicate is only called when bilevel_derived_dual_bounds is off, but NOT for the reason one might assume. consensus() memoizes a scan of model_, so calling it earlier looks like it would move the snapshot the fingerprint is taken from -- it does not: gated_network::detect() reads only PRIMAL column bounds (leader/node/gate columns), while derive_and_apply_lambda_bounds() writes only DUAL columns (first_dual_var_idx_ + r). The fingerprint is invariant to the derivation either way. The gate is kept because it is cheap and avoids perturbing a memoized scan for no benefit on the default path; consensus()'s real first site is enable_sd_exact_mode().

## Slater cap headroom incident (from kkt_reformulation.h, compute_slater_dual_bounds; pipeline removed 2026-10-25)

An EXACTLY tight Slater cap can sit at a value the stationarity rows force. Observed on general20-20-20-20-20-5: dl_j = 1e5 forces lambda_r = 1e5 + mu >= cap, so propagation fixes pair duals at positive values and a latent B&B bug then prunes the optimum (spurious global Infeasible). Hence the small relative headroom (relax factor clamped >= 1 so a typo or atof parse failure cannot tighten below the certified value).

## Slater aux-LP cost profile (from kkt_reformulation.h, compute_slater_dual_bounds; pipeline removed 2026-10-25)

- Building the aux HPR with the dual block attached made each alpha LP re-solve the large model: 17 s of 19 s on bmilplib_410_8. The (x, y)-projection of HPR + duals equals the plain HPR, so the dual block is omitted.
- Dense objective flips made the alpha phase dominate: 12.6 s of 14.9 s on bmilplib_410_8 -- hence sparse flips.
- Charnes-Cooper loop: coverable duals solve in ~1 ms; UNCOVERABLE duals cost a full phase-1 infeasibility proof each and dominate on instances with many of them (bmilplib_410_8: 574 duals, 455 uncoverable, ~22 s total; interdiction/miblp instances: < 0.05 s) -- hence the coverability screen.
- The box alpha (interval arithmetic instead of exact alpha LPs) lost ALL coverage on miblp/bmilplib, whose x boxes are wide; the box value is still used as a fallback attempt before each LP.
  **Polarity flipped 2026-09-11: box became the default and the exact LP opt-in.** This finding was not overturned -- it was accepted. Slater as a whole was opt-in and measured NEGATIVE (geomean 1.275, 64 slower / 0 faster, `slater-apply-300`) and has since been removed, so the families where box loses coverage are families where the feature was not paying anyway; the cheap default kept Slater usable as a diagnostic without an LP per row. If Slater is ever revived as a performance lever on miblp/bmilplib, use the exact alpha LP -- and re-measure, because the above was recorded before the aux LPs carried any deadline.

## optimize_over sparse objective swap: perf history (from kkt_reformulation.h, optimize_over)

optimize_over is called once per row/pair -- up to tens of thousands of times on row-heavy instances (the -R overestimator loop in add_first_oes_to) -- always against the same handful of persistent models. Rebuilding and setting a DENSE cost vector of size num_col per call is O(num_col) regardless of objective sparsity; O(num_col) x O(num_rows) calls is exactly the anti-pattern already fixed once in InstanceLoader (see hgs_all_constrs_lhs). Hence the diff-based sparse swap keyed on the previous call's nonzeros.

## optimize_over kError fallback incident (from kkt_reformulation.h, optimize_over)

The first call per model is the FULL root relaxation, deliberately cold-started without presolve or a warm basis (so later calls in the loop warm-start). On a large/degenerate instance that cold start can numerically break down before HiGHS reaches any model status: observed on irish-electricity_0_100, Highs::run() returned kError after 150+ s of non-converging Phase-1 primal simplex. That is exactly as untrustworthy as a SUBOPTIMAL status, so it gets the same safe no_bound fallback instead of throwing and crashing the whole solve.
# Misc — notes on the MIP-layer code

## rowBoundsLocallyModified: the two observed regressions (from HighsLpRelaxation.cpp, rowBoundsLocallyModified)

A dual proof (Farkas certificate of an infeasible node LP, or the
objective-bound proof) built from node-locally pinned row bounds is valid
only inside that subtree; using it as a global conflict/cut silently removes
feasible regions -- observed as spurious global infeasibility on
general20-20-10-20-20-4.

The baseline is the GLOBAL DOMAIN's row bounds, not the model's: pair
probing pins rows globally (valid for every improving solution, the same
cutoff-conditional class as reduced-cost fixing), and proofs derived under
those pins are valid for the remaining search. Comparing against the model
instead permanently disabled all dual proofs after the first global pin --
observed: probing regressed the 60s bound on interdiction40-9 from 49 to 35
although its pins were applied at the root.

## propagate() scratch-buffer allocation cost (from HighsDomain.cpp, propagate)

The scratch space used to be `new HighsDomainChange[changedboundsize]` per
call, which is a malloc AND -- because HighsDomainChange has a user-provided
default constructor -- a default-construct of every element on every call.
With 2*nnz entries that is ~150 kB of pointless initialisation per
propagate() on interKP-400, and propagate() runs ~1.2M times per solve
(~65x per node): ~180 GB of writes for values that are all overwritten
before use. The per-object buffer (only ever grows) removes that. Its only
internal callers are in setDomainChangeStack, which propagate() never calls,
so one buffer per domain is safe.

## Retired "model may be relaxed" warning in the row-pair remap (from HighsMipSolverData.cpp, remapComplementarityPairs)

There used to be a "model may be relaxed" warning on the row-and/or-dual-
column-gone path, keyed on the dual not being pinned at zero. It could not
do its job: a row legitimately pinned to an EQUALITY has residual
identically zero, so the pair holds for any dual value and the dual is
correctly still positive -- but once the row is gone its bounds cannot be
inspected, so the equality case is indistinguishable from a genuine
relaxation there. It therefore fired on sound reductions (305 times on
co-100_0_100, and on weish10/weish11 where row 16 was pinned to [1,1] and
then deleted). The check now lives in
HPresolve::dropResolvedComplementarityPairs, which sees all three release
reasons at the moment of release and warns only for the case that actually
relaxes the model.
