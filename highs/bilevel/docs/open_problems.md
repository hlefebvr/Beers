# Open problems

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged from source comments: OPEN problems (cuts)

## OPEN: compl-substituted SD candidates cut off a true optimum on miblp_20 (from HighsSdProjectedCuts.cpp, chooseCand)

Status: OPEN soundness question.  The candidates are gated OFF by default
(HIGHS_SD_COMPL_CANDS, with per-candidate switches HIGHS_SD_COMPL_C1/C2);
do not enable them until this is resolved.

The compl-substituted overestimator candidates use, at bilevel-feasible
points, z = b*u - u*v (v = D_i y), so overestimating z means UNDERestimating
u*v: UE1 = ulo*v + vlo*u - ulo*vlo, UE2 = uhi*v + vhi*u - uhi*vhi.  Validity
of the aggregated cut is claimed only at bilevel-feasible points, so
candidates valid THERE are admissible.  Empty expr2 (D_i = 0) gives
v = vlo = vhi = 0 and the exact candidate z = b*u.

On miblp_20_20_50_0110_15_5 (lp-lp, row-pair reformulation, <= rows) the c1
candidate cuts off the known optimum: the solve converges to -245.5 against
the true -285.8, even though every ingredient checks out in isolation (b
matches the model rhs, C+D reconstruct the rows exactly, indices are global,
the McCormick underestimator algebra is standard).  Root cause open --
suspect the pair/dual semantics on this reformulation variant differ from
the lambda_i*r_i=0 assumption the substitution relies on.

The candidates were performance-neutral on all measured families, so nothing
is lost by keeping them gated off while this stands.
