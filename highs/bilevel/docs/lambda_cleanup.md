# Lambda cleanup

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged from source comments: lambda cleanup

## Default-ON flip: the full-corpus measurement (from HighsLambdaCleanup.cpp, lambdaCleanupEnabled)

HBS_LAMBDA_CLEANUP was flipped to default ON after measuring it on the full
curated set (434 instances, -t 300, -j 1) against the same binary with the
flag off:

- 328 solved vs 320, ZERO instances lost;
- geomean time 0.70 vs 0.80 (-11.8%);
- shifted geomean (+10) 3.15 vs 3.72 (-15.4%);
- 756k nodes against 2035k -- the search tree is cut by 63%.

The eight gains are bab2_0_100, bab6_0_100, ex10_0_100, ex10_50_50,
lseu-0.900000, mod010-0.500000, nursesched-sprint02_0_100 and
satellites2-40_0_100, every one of them a 300s timeout turned into a proof.

## Uniform vs gap weighting (from HighsLambdaCleanup.cpp, objective swap in run)

Default is uniform: w_i = 1.0 per violated-partner pair.
HBS_LAMBDA_CLEANUP_W=gap restores w_i = |partner value|, the true
complementarity gap sum w_i lambda_i, whose optimum 0 certifies that a
complementary point exists at the node.  Uniform gives up that exact-gap
reading -- but an optimum of 0 still means every violated pair's dual can be
driven to zero, which is the property the incumbent overlay and the
load-bearing test actually use, so the soundness contract survives.

Measured over 434 instances at -t 300, uniform is the better weighting under
BOTH ranks, and the effect is independent of the rank:

- veto:    geomean 0.976, nodes 0.963, 73 faster / 47 slower, +1 solved
- product: geomean 0.984, nodes 0.923, 68 faster / 44 slower, +1 solved

The shared gain is satellites2-60-fs_0_100 (~73s against a 300s timeout
under both ranks, so it is the WEIGHTING that wins it, not the rank).  Under
product it additionally recovers biella1_0_100 (37.1s against a timeout) at
the price of mod010-0.500000 (257s of a 300s budget, i.e. the marginal one)
-- a 2-for-1 trade.
# Lambda cleanup — narratives moved from highs/mip (staging)

## Rank-mode measurements and the guarded dead end (from HighsSearch.cpp, pair-branching lc_rank post-pass)

Two ranking modes over the raw survivors (HBS_LAMBDA_CLEANUP_RANK). Two
independent choices sit behind them: which pairs may WIN (all, or only those
whose cleaned dual stays positive), and which dual enters the SCORE (raw, or
cleaned).

* product (DEFAULT): no filter, score with the CLEANED dual, which replaces
  the arbitrary vertex value in the score.
* veto (HBS_LAMBDA_CLEANUP_RANK=veto): filter on the cleaned dual, score
  with the RAW one. Branch on the most-violated pair, but only among the
  ones stationarity actually forces (load-bearing) -- the property the
  incremental root basis lineage selects for implicitly.

MEASURED, 434 curated instances, -t 300 (see also the older 10-seed paired
sweep whose interKP-1/interKP-2/general20-4 regressions no longer reproduce
-- it predates the bound-pairs merge).

Under the DEFAULT uniform weights product beats veto on every metric with NO
flips in either direction: geomean 0.965, shifted geomean (+10) 0.959, 15%
fewer nodes, 66 faster / 40 slower, both at 328 solved. That is what makes
it defaultable.

Under the OLD gap weights it was a wash and NOT safe to default: 3.5-4.3%
faster on the geomeans with 11% fewer nodes, but at EQUAL solved count (327
each), because its one win (mod010-0.500000, 257s of a 300s budget) was paid
for by one decisive loss -- biella1_0_100, which veto closes in 479 nodes /
33.7s and product did not close in 300s / 16295 nodes, never finding a
primal solution at all. Verified a rank effect and not a build artifact:
veto solved it identically on the pre-fix and post-fix binaries (479 nodes,
33.70s vs 33.76s). Uniform weights remove that loss.

Why it failed there: scoring with the cleaned dual discards the violation
magnitude that says how badly a pair is violated at the CURRENT point, so
the pick is driven by cleanup output instead. Measured on that instance,
product overrides the raw pick at 98.1% of nodes (picks-changed 15299 of
15591 calls) against veto's 12.1% (58 of 478), while the cleanup zeroes
54.5% of duals vs 2.8% -- the zeroed pairs' scores collapse to ~0 and the
argmax turns arbitrary. Cleanup then costs 67.2s of the 300s budget, against
veto's 1.15s.

DEAD END, do not re-try: a third "guarded" mode -- product's score with
veto's positivity filter -- was implemented and measured on the theory that
product was promoting pairs the cleanup had zeroed. It was not. Guarded is
IDENTICAL to product on biella1_0_100 (16319 nodes, 15610 calls, 15312
picks-changed, every digit matching) and on interdiction45-1 /
general20-20-10-20-20-4 / 2AP05-1 / weish10.dat-100, differing only
marginally on enigma-0.500000 (53697 -> 52620 nodes) and mod010-0.500000
(14200 -> 14225). The filter essentially never binds, because product's
picks DO have a positive cleaned dual -- it just orders them badly. The win
and the blowup share one cause, the cleaned dual in the score, and no
admissibility filter separates them.

## Committing the cleaned winner (from HighsSearch.cpp, lc_rank commit)

Committing a different column with the raw winner's pin branches the wrong
bound spec, which makes no-op children (observed as an openNodesToQueue
spin) or an unsound wrong-side pin -- hence the cleaned winner is committed
with EVERY per-winner field the raw loop assigns, including the bound-aware
pin (col_boundtype/col_boundval). Branching points stay the RAW clamped
values: they feed pseudocost observations, which must describe the node the
child was actually cut from -- only the RANKING used cleaned duals.

## The col_value branching-point bug (from HighsSearch.cpp, lc_rank commit)

The branching POINT is the column VALUE, not the residual (pseudocost deltas
are boundval - point). They coincide only for the historic at_upper=false,
bound_val=0 encoding; every bound pair with a finite ub is at_upper=true
with bound_val=ub, where primal = ub - col_value. Storing the residual there
fed every pseudocost observation of a cleanup-overridden pick the wrong
delta (and mis-tested the "branching_point != boundval" skip gate). Same
class as the pin fix in 41bc605d3, which synced col_boundval/col_boundtype
after the bound-pairs merge and missed col_value.
