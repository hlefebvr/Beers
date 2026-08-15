# Dense kernel

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# dense_kernel narrative moved from core simplex source comments

## Development step diary (from highs/simplex/HEkkDenseResolve.cpp, file header and body comments)

The dense small-LP dual-simplex warm-restart kernel was built in numbered
steps, and the source comments used to carry the step tags:

- STEP 1: proved the conventions on the warm state consumed from
  info_/basis_ (baseValue_, workValue_, workDual_, nonbasicFlag_,
  nonbasicMove_, basicIndex_, workLower/Upper_, workCost_+workShift_):
  logical col = +e_i, Ā = [A | +I]; x_B = B^{-1} b_hat with
  b_hat = -Σ_{nonbasic} ā_v·workValue_[v]; c_B[k] = (workCost_+workShift_)
  at basicIndex_[k]; d_v = (workCost_+workShift_)_v - ā_v^T(B^{-T} c_B).
- STEP 2: the full dense dual-simplex pivot loop, run to completion on
  scratch, still non-committing (shadow mode, HBS_DENSE_KERNEL).  The
  shadow-compare hook in HEkk::solve stashes {status, objective, pivot_count,
  structural primal}, sets dense_shadow_pending_, and denseShadowCompare()
  asserts verdict + objective agreement with the full solver after it runs.
- STEP 4: commit mode (HBS_DENSE_KERNEL_COMMIT): on kernel SUCCESS write the
  result back into basis_/info_/model_status_ and skip the full solver
  (cases M1/M3/B1); any bail falls through to the full solver from the
  untouched warm state.
- STEP 5a: parent B^{-1} cache.  Cache the dense inverse at a genuine
  terminal verdict, tagged by the scratch basicIndex; a child node inheriting
  the basis (bounds-only change) hits the cache and skips the O(m^3)
  Gauss-Jordan rebuild.  HBS_DENSE_NO_BINV_CACHE forces every node to miss,
  isolating the Gauss-Jordan cost so the cache's real payoff is measurable.
  Drift guard: a cache reuse whose entry cross-check fails is rebuilt from
  scratch and re-checked (the cross-check compares against
  info_.baseValue_/workDual_, which HiGHS re-factored INDEPENDENTLY that
  node); if it still fails the divergence is not a stale cache and the kernel
  bails.
- STEP 5b: incremental rank-1 carry of x_B and d each pivot (O(m)/O(n),
  reusing the pivot's alpha_q FTRAN column and alpha_r pricing row) replacing
  the per-pivot from-scratch recomputePrimal()+recomputeDual() (each O(m^2)).
  From-scratch recomputes remain only (a) at termination (drift-free
  objective, design doc §7), (b) on the accuracy alarm, and (c) on the
  scheduled periodic refactor.  maxResidual() cadence default K=1 validates
  B^{-1} every pivot so termination trusts it; HBS_DENSE_RESID_K raises the
  cadence for measurement, in which case a final maxResidual runs before an
  OPTIMAL verdict is accepted.  HBS_DENSE_INCR_CHECK is the dev cross-check
  that recomputes from scratch after each incremental update and prints any
  disagreement.
- B2 (deferred): the full solver can stop early on the MIP cutoff
  (kObjectiveBound); the kernel ignores the cutoff and solves fully, so the
  shadow counters verify consistency with the cutoff instead of treating it
  as a mismatch.

## Verdict (2026-08-15): experiment scaffolding removed

The dense-kernel code (HEkkDenseResolve.cpp, the HEkk state block, and the
two HEkk::solve hooks) was removed from the tree on 2026-08-15. It was
unreachable by default (HBS_DENSE_KERNEL / HBS_DENSE_KERNEL_COMMIT env gates
only) and never recorded a win. The code is retrievable from git history at
commit 5223b068a.
