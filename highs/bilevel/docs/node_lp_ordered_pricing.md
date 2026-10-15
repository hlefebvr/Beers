# Ordered row pricing for dual-simplex cutoff checks

The exact objective-cutoff check often multiplies a dense LP matrix by a very
sparse BTRAN vector. Column pricing still reads every eligible coefficient.
The candidate uses the resident partitioned row matrix to visit only rows
whose actual multiplier is nonzero. This specializes one operation inside
HiGHS; factorization, pivoting, infeasibility recovery and primal maintenance
retain their existing implementation.

## Eligibility and arithmetic

Eligibility is cached when the resident row matrix is rebuilt. Every original
column must contain finite coefficients and strictly ascending unique row
indices. The row partition must remain valid and in the current scaling
space. Every multiplier must be finite. Unsafe fast-math builds retain column
pricing. The row work estimate includes nonbasic coefficient visits and the row scans
and result packing. It must be at most half the eligible column coefficient
work; otherwise the original path remains selected.

The dedicated kernel visits rows in ascending order, accumulates only selected
nonbasic columns, performs no intermediate tiny-value clipping, and applies
the column kernel's strict final `fabs(product) > kHighsTiny` test. This
preserves each column's contribution order. It does not use the general row
pricing kernels, which have different clipping and accumulation rules.
Partition swaps do not change the contribution order. Bounds and costs can
preserve eligibility; structural/coefficient/scaling and basis restoration
invalidations cause the resident row matrix and eligibility to be rebuilt.

Contribution order alone is not a portable bitwise arithmetic guarantee:
compilers can contract multiplication and addition differently between a
scalar reduction and a row scatter. Every predicted successful cutoff and
nonfinite estimate therefore runs the original column oracle before the
existing bound calculation and publication. No new pruning decision uses
unconfirmed row products. Fixed nonzero columns remain in the bound; fixed
zero columns are completed by column pricing only after a confirmed cutoff.
Pinned row contributions remain. A finite row-estimate miss can delay cutoff
if arithmetic differs; shadow and trajectory controls expose this possibility.

`HBS_EKK_CUTOFF_ROW_PRICE=0` disables the candidate. The process gate is cached;
use separate processes for controls. Rebuilding the resident row matrix still
computes eligibility with this switch off, so compare with the pre-change
binary as well when measuring setup costs. `HBS_EKK_CUTOFF_PRICE_SHADOW=1` with an
active trace/replay timing sink compares every selected row check against the
oracle, including missed cutoffs. Shadow overhead is not throughput.

## Local evidence

Measurements pending. The preceding observational study found an average
2.02% nonzero cutoff BTRAN vector on the dense xuLarge1000 workload. Eligible
column pricing visited 429,458,096 coefficients across 393 warm checks; the
existing row shadow visited 13,917,273. That general row kernel had small
nonzero product differences and is not the production replacement. The
ordered kernel and column confirmation described above are the candidate.

No campaign was launched on motherbase. Full aggregate performance remains
for the owner's later evaluation campaign.
