# Open problems

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

## OPEN QUESTION (code deleted, cause never diagnosed): compl-substituted SD candidates cut off a true optimum on miblp_20

Status 2026-09-20: the code this was observed in is GONE — the lazy SD
separator (`HighsSdProjectedCuts.cpp`, `chooseCand`) and its gates
(`HIGHS_SD_COMPL_CANDS`, `HIGHS_SD_COMPL_C1/C2`) were deleted in the 2026-09
SD cut cleanup, with the candidates still gated OFF. The root cause was never
diagnosed, so the observation is kept as a caution for any future
complementarity-substituted candidate, in particular because the live
root-aggregation template still carries compl-substituted overestimator forms
(`HBS_R_COMPL_OES=1`, default; certified as a whole via `sdagg-root4-300` and
`TestSdBruteForce`, but never root-caused against this record).

The original record: the compl-substituted overestimator candidates used, at
bilevel-feasible points, z = b*u - u*v (v = D_i y), so overestimating z means
UNDERestimating u*v: UE1 = ulo*v + vlo*u - ulo*vlo, UE2 = uhi*v + vhi*u -
uhi*vhi. Validity of the aggregated cut was claimed only at bilevel-feasible
points, so candidates valid THERE are admissible. Empty expr2 (D_i = 0) gives
v = vlo = vhi = 0 and the exact candidate z = b*u.

On miblp_20_20_50_0110_15_5 (lp-lp, row-pair reformulation, <= rows) the c1
candidate cut off the known optimum: the solve converged to -245.5 against
the true -285.8, even though every ingredient checked out in isolation (b
matched the model rhs, C+D reconstructed the rows exactly, indices were
global, the McCormick underestimator algebra is standard). Root cause open —
suspect the pair/dual semantics on the ROW-PAIR reformulation variant differ
from the lambda_i*r_i=0 assumption the substitution relies on. Anyone
building a new compl-substituted candidate for row-pair models should
reproduce this instance first.
