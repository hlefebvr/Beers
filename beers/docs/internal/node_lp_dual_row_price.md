# Ordered row PRICE in `computeDual`

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](../untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

`HEkk::computeDual` forms reduced costs from one BTRAN and a full nonbasic
PRICE, `priceByColumnSelect(nonbasicFlag_)`. On dense node LPs that PRICE
dominates the call although the BTRAN result is usually sparse:
[the reconstruction profile](node_lp_reconstruction.md) attributes about 98%
of `computeDual` time to it on xuLarge1000. The row-wise PRICE (formerly a
default-on switch) computes the same products through the nonbasic prefix of the resident
partitioned row matrix, visiting only rows whose multiplier is nonzero. It
uses the same `priceByRowSelectOrdered` kernel as
[ordered cutoff pricing](node_lp_ordered_pricing.md). Every `computeDual`
caller (solve entry, rebuild, cleanup, phase changes, primal simplex) shares
this single PRICE site.

## Why the products are bitwise identical

The column scan computes, for each selected column, `v = 0; v += pi[r] * a`
over the column's entries in stored order, then keeps `v` only if
`fabs(v) > kHighsTiny`. The row kernel walks rows in ascending index order,
skips rows with `pi[r] == 0`, adds `pi[r] * a` into `result[col]` for selected
prefix entries, and applies the same strict final test, writing `+0` for
rejected or unselected columns.

- With strictly ascending row indices per column, every column receives its
  nonzero-multiplier terms in the same order in both kernels. Swaps within a
  row's partition only reorder different columns.
- A skipped term is `(+/-0) * a` with finite `a`, i.e. a signed zero. Both
  accumulators start at `+0`; under round-to-nearest an accumulator can only
  become `-0` by adding `-0` to `-0`, so it never does, and adding a signed
  zero leaves `+0` or any nonzero/infinite/NaN partial sum unchanged. Skipping
  these terms therefore reproduces every partial sum exactly.
- The final filter maps NaN and every value at or below `kHighsTiny` to `+0`
  in both kernels. The kernel applies no intermediate tiny clipping (unlike
  the general row PRICE kernels).
- Both kernels use the same statement shape, so a compiler that contracts
  multiply-add does so in both. On the local arm64 build both compile to
  `fmadd`; they are out-of-line functions in a translation unit separate from
  `HEkk.cpp`. Because contraction is a compiler decision, a one-time runtime
  probe (`HEkk::orderedRowPriceArithmeticAgrees`) runs both kernels on inputs
  whose result differs between fused and unfused rounding, on a cancellation
  residual and on the tiny boundary. A disagreement disables the row path for
  the process.

## Guards

The row kernel is used only when all of these hold; otherwise the column scan
runs unchanged:

- not a fast-math / finite-math build (same `#if` guard as the cutoff code);
- `status_.has_ar_matrix`, the matrix had strictly ordered finite columns when
  built (`ar_matrix_cutoff_eligible_`), and the retained canonical copy still
  matches the current matrix epoch, generation, scaling and size
  (`arRetainedMatches()`);
- `ar_partition_flag_` equals `nonbasicFlag_` for every structural column
  (an O(n) proof that the nonbasic prefix is exactly the current nonbasic
  set; it is maintained by every pivot, repartition and rebuild);
- the arithmetic probe agrees, and every multiplier is finite.

Basic columns are never in the prefix and are written as zero, as before.
Fixed nonbasic columns stay in the prefix and are priced, matching the column
scan; computeDual has no fixed-zero omission.

## Density switch

The decision is a pure function of pi, the matrix and the partition, so it is
the same in every run reaching the same state. A column scan accumulates each
column through one dependent multiply-add chain, so long columns are latency
bound, whereas row updates within a row are independent. Per coefficient,
the row kernel cost about 1.25x the column scan with short columns and about
0.6x with long ones (measured from both kernels on every call of local solves
of xuLarge1000-1, bmilplib_410_8, OR30x250-0.25_6.dat-50, drayage-25-23_0_100
and enigma-0.5). With `long` meaning an average column length of at least 32:

```
row work    = w * (nonbasic entries in rows with pi != 0) + m + n
column work = (nonbasic entries) + n,   w = long ? 0.6 : 1.25
```

The row kernel runs when `row work <= column work`. With short columns, a
valid BTRAN index count above 80% of the rows is refused without the O(m)
scan. The weights were chosen in-sample on those five instances; they affect
only speed, not results.

## Diagnostics

The row path is unconditional outside finite-math builds since 2026-10-20
(its off switch for A/B runs was removed). Bitwise agreement with
the column scan is checked directly by the `[highs_lp_solver]` unit cases, which
compare both kernels on every selected input. (An observational shadow mode
ran the other kernel on every call during
development; it was removed on 2026-10-20 and its trace slots are reserved.)

Trace version 9 records per-record PRICE calls, row calls, guard and density
refusals, coefficients visited and the column-scan equivalent, and row time.
The header slot of the removed gate is reported and ignored on replay.

## Local evidence (2026-10-15, Mac arm64)

All measurements are local, with machine load averages between about 4 and
18 from other processes; they are not benchmark claims.

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](../solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

Outcome identity (same binary, `-t 300 -j 1 --highs-option mip_max_nodes=300`,
`lp-lp` except T1-6-2 with `mip-lp`): ON, OFF and SHADOW agree exactly on
status, primal and dual bound, nodes, LP iterations and synthetic ticks for
interdiction55-10, general20-20-10-20-20-4, rndgraph-25_1-3-3_002,
bmilplib_410_8, xuLarge600-1, xuLarge1000-1, enigma-0.500000,
drayage-25-23_0_100, OR30x250-0.25_6.dat-50 and T1-6-2. Shadow made 22,173
comparisons across these runs with 0 bit mismatches (and 2,128 with 0 across
the `[highs_lp_solver]` unit tests). enigma and rndgraph node LPs have
unordered columns and refuse 1,305 of 2,608 and 445 of 1,889 calls.

Replay, five alternating ON/OFF pairs of one capture each, medians
(identical outcome digests, iterations and zero mismatches in every replay):

| Trace, group | Solve s ON / OFF | `compute_dual_price` s ON / OFF | Visited nnz ON / OFF |
| --- | ---: | ---: | ---: |
| xuLarge1000-1 warm (80) | 0.2053 / 0.3006 (-31.7%) | 0.0580 / 0.1485 (-60.9%) | 92.4M / 129.2M |
| xuLarge1000-1 restore (30) | 0.4365 / 0.5518 (-20.9%) | 0.0515 / 0.1615 (-68.1%) | 82.9M / 141.8M |
| OR30x250 warm (305) | 0.2765 / 0.2752 (+0.5%) | 0.00679 / 0.00729 (-6.9%) | 8.14M / 9.58M |
| drayage-25-23 warm (160) | 4.182 / 4.186 (-0.1%) | 0.0544 / 0.0626 (-13.1%) | 28.9M / 41.7M |
| drayage-25-23 restore (78) | 12.546 / 12.560 (-0.1%) | 0.0774 / 0.0820 (-5.7%) | 44.6M / 52.2M |

xuLarge1000's five ON warm times (0.195–0.207 s) do not overlap the OFF
times (0.294–0.301 s). Native solves with `BEERS_NODE_PROFILE=1`, alternating
pairs, median node-LP time: xuLarge1000-1 0.529 s vs 0.759 s (3 pairs, -30%;
wall 10.03 vs 11.48 s); drayage-25-23 16.45 vs 16.21 s (3 pairs, within the
observed spread); OR30x250 0.318 vs 0.311 s (8 pairs, +2.2%, spreads
0.304–0.329 and 0.303–0.320). The OR native difference is not visible in the
replay's `compute_dual` time (+0.1%) and is unexplained; treat sparse families
as neutral-to-slightly-negative pending a benchmark.

The change adds no persistent storage: it reads the resident row matrix and
the existing retained partition flags.
