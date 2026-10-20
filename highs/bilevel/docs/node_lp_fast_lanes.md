# Node lp fast lanes

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

> **Read this first.** The section headings below name symbols that **no longer exist**:
> `optimizeLpNodeWarmFast` was renamed to `optimizeLpNodeResolve`, and the lean lane
> (`optimizeLpNodeLeanScaled`) was removed outright. Both changes are recorded in
> [Renames + lean-lane removal (2026-08-16)](#renames--lean-lane-removal-2026-08-16) at the
> end of this file; the narratives themselves are still accurate, only the names moved.
>
> For the current state of the LP and simplex layer as a whole — including the pieces this
> file does not cover (density carry-over, fresh-dual reuse, the probe anchor, cut lifetime,
> and the build-level flag) — see [`lp_groundwork.md`](lp_groundwork.md).

# node_lp_fast_lanes narrative moved from core lp_data/simplex source comments

## Warm-fast lane: warm signal and scaling rationale (from highs/lp_data/Highs.cpp, Highs::optimizeLpNodeWarmFast)

Between node re-solves the LP is moved back out of EKK, so the EKK status
flags are reset; the warm signal is a valid HiGHS basis (callSolveLp
re-associates the preserved factors via moveLp/setBasis).  Scaling is fine:
callSolveLp/solveLpSimplex handle existing scale factors identically
regardless of caller (they require only that the LP is unscaled *in place* at
entry, i.e. !is_scaled_).  The fast lane only skips the calledOptimizeModel
preamble, which is orthogonal to scaling.

Why the preamble is a no-op: the MIP domain guarantees consistent bounds
before a node re-solve, the LP dimensions are stable, and presolve is
root-only -- so handleInfCost, exactResizeModel,
completeSolutionFromDiscreteAssignment, infeasibleBoundsOk, ensureColwise, the
large-value scan and the presolve/basis decision all do nothing for this call
shape.

## Scaled lean lane: call-graph detail (from highs/lp_data/Highs.cpp, Highs::optimizeLpNodeLeanScaled)

Preconditions (can_scaled_lean) guarantee a warm, colwise, non-QP, constrained
node LP that is unscaled *in place* (is_scaled_ == false) with a valid basis
and matching sizes -- exactly what optimizeLpNodeWarmFast would drive through
callSolveLp/solveLp into solveLpSimplex's simplex branch.  The lane reuses
solveLpSimplex UNCHANGED (so scaling + the Refine second solve are handled
identically) and removes only the outer indirection:

    optimizeLpNodeWarmFast: preamble -> callSolveLp -> solveLp -> solveLpSimplex
                                     -> returnFromOptimizeModel
    scaled lean lane:       preamble -> [solveLp setup] -> solveLpSimplex

returnFromOptimizeModel (with undo_mods=false) is all debug checks + optional
reporting + returnFromHighs's flag/clock bookkeeping; skipping it is what the
unscaled lean path already does, bit-identically.

## Debug-level guard before the HighsInfo copy (from highs/lp_data/HighsSolutionDebug.cpp, debugHighsSolution)

The overload is called from Highs::returnFromOptimizeModel(), i.e. once per
node LP re-solve on the B&B hot path, and HighsInfo's copy constructor runs
initRecords(), which heap-allocates one InfoRecord (each owning two
std::strings) per info field -- tens of mallocs per node for a function that,
at the default highs_debug_level of 0, does nothing but return kNotChecked.

## Carried DSE weights: derivation and measurement (from highs/lp_data/HStruct.h, HighsBasis)

The MIP re-installs a stored basis on ~44% of nodes when it backtracks;
without carried weights each re-install forces HEkkDual to recompute them from
scratch at a cost of one BTRAN per row.  Scattering by variable is the same
device HEkk already uses to carry weights across an INVERT permutation.

Row-append special case, derivation: appending a row whose logical is basic
gives

    B_new = [ B  0 ]   so   B_new^-1 = [   B^-1    0 ]
            [ a  1 ]                   [ -a B^-1   1 ]

i.e. row i < m of B_new^-1 is just [ B^-1_i, 0 ] and its weight ||B^-1_i||^2
is UNCHANGED.  Column indices are unaffected by a row append and the new
logicals take fresh indices at the end of the variable space, so a shorter
carried vector is exactly a prefix of the current one.  dse_num_col pins the
column count, since adding columns would renumber every row variable and
invalidate that reasoning.

## Frozen random vectors: pathology measurement (from highs/simplex/HEkk.cpp, HEkk::initialiseSimplexLpRandomVectors)

Regenerating the three random vectors costs two Fisher-Yates shuffles +
num_tot fraction() draws per call -- pure fixed per-call overhead on
same-dimension warm re-solves.  Reuse never affects the returned optimum
(perturbation is cleaned up before the true objective is reported).

Freezing the tie-break sequence is NOT bit-identical to regenerating it, and
on some instances (e.g. cmflsp50-24-8-8_0_100) the frozen sequence induces
degenerate warm re-solves: ~90% of node LPs blow up to 32+ simplex iters
instead of terminating in 0, ~13x fewer nodes explored in the same wall time.
The adaptive guard latches freezing off once the windowed mean crosses the
threshold, so the pathological instances fall back to the safe
regenerate-every-call baseline while the common case keeps the per-call
saving.  (HBS_FREEZE_NOGUARD, which reproduced the pathological behaviour
for A/B, was DELETED 2026-09-11 -- the guard is now unconditional.)

## Frozen-randvec backstop guard (from highs/simplex/HEkk.cpp, HEkk::returnFromSolve)

The primary guard lives at the node-LP layer (HighsLpRelaxation::run) and
covers the resident node relaxation solver, whose warm-fast lane does not
reliably carry the per-solve flag down into returnFromSolve.  The backstop
covers any other HEkk instance whose solves do flow through returnFromSolve
(e.g. the bilevel lower-level LP solvers): if such a solver reused the frozen
vectors this solve, its iteration delta is a direct sample of whether the
frozen sequence is healthy (~0 iters) or pathological (tens/hundreds).
Latching off means regenerate-every-call, the safe baseline.

Finding (2026-10-15): the backstop also runs on the resident node LP's HEkk,
whose solves do reach returnFromSolve, and samples its root re-solves. Those
average more than 24 iterations, so on 4 of 5 captured traces (cap6000-0.9,
mine-166-5_0_100, mitre-0.1, xuLarge1000-5) it latched freezing off at the
16th resident solve, before the tree started; the tree then regenerated the
vectors on every solve. The opt-in `HBS_FREEZE_GUARD_TREE` sampled warm
tree node solves only (not solves from a reinstalled basis) and switched the
backstop off for that one solver. It kept freezing alive on cap6000 and
ic97, but end-to-end it measured within noise (set50 time 1.001, tl43
time-limit node rate 1.019 with seed spread 0.990-1.075, nothing newly solved;
neos-950242 slower on every seed) and was removed on 2026-10-17; see
[measured negatives](measured_negatives.md#node-lp-matrix-bookkeeping).
Both remaining guards belong to the tuned `highs` LP backend: the relaxation
feeds the warm `resolveLp` re-solves to
`HighsLpBackend::sampleNodeResolveIterations`, and the backstop runs in
`HEkk::returnFromSolve`. Other backends have neither guard.
# Node-LP fast lanes — narratives moved from highs/mip (staging)

## Adaptive frozen-randvec guard (from HighsLpRelaxation.cpp, run)

A warm node re-solve on the resident simplex solver makes itercount a direct
sample of whether the frozen tie-break sequence is healthy (warm re-solves
terminate in ~0 iters) or pathological (blown up to tens/hundreds). The
guard feeds a windowed mean; once it crosses the threshold, the solver stops
freezing for the rest of the solve (regenerate every call == safe baseline).
Turning `simplex_freeze_random_vectors` off and HBS_FREEZE_NOGUARD
(freezing on, guard off) both make the guard a no-op via the solver-side
gate (the HBS_NO_FROZEN_RANDVEC force-off was removed on 2026-10-20). Sampling stops once freezing is already off on the solver (e.g.
latched by the HEkk-level backstop from a lower-level LP solve): those
samples measure regenerated, not frozen, vectors and would only pollute the
window.

---

## Renames + lean-lane removal (2026-08-16)

The lean lane (`HBS_LEAN_RESOLVE`, `optimizeLpNodeLean`/`optimizeLpNodeLeanScaled`)
was REMOVED after `leanresolve-300` measured its increment over the warm-fast
lane as a wash (328 solved both, geomean 0.78 vs 0.78) -- it only skipped
provably no-op wrapper work.

Renames (clean break, no aliases):
* `optimizeLpNodeWarmFast` -> `optimizeLpNodeResolve`
* `nodeLpWarmFastApplicable` -> `nodeLpResolveApplicable`
* `HighsNodeProfile::warmfast_*` -> `node_resolve_*`
* env knob `HBS_NO_RESIDENT_LP` (set = lane off) -> `HBS_NODE_LP_FAST`
  (default ON, `=0`/`off` disables, parsed by hbs_env_on)

Measured value of the lanes (434 curated, -t 300, binary 701f72c43):
dispatch ladder ~2.5% geomean (`residentlp-off-300`); all env-gateable LP
tweaks incl. in-simplex ~11% (`lpall-off-300`).
