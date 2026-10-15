# Positioned row-matrix partition update

Every simplex pivot calls `HEkk::updateMatrix`, which keeps the resident
partitioned row-wise matrix (`ar_matrix_`) in step with the basis: in each row
of the entering column the entry moves from the nonbasic prefix to the basic
suffix, and in each row of the leaving column the reverse.
`HighsSparseMatrix::update` finds each entry by scanning its row from the row
start (entering column) or from the partition end (leaving column). On dense
node LPs this scan dominates the pivot's matrix bookkeeping: with about 1,000
entries per row and 500 per column, one pivot visits on the order of 10^5 row
slots. A profile of the xuLarge1000-1 tree attributed 8.4% of the whole MIP
solve and 10.2% of tree time to it (see "Why this lever" below).

`HBS_EKK_AR_POSITION_UPDATE` (default on) finds the same slot through a map
from column-wise entry to row-wise slot, and performs exactly the original
swaps. It changes neither the matrix layout nor any pivot.

## Why the layout is bitwise identical

`HighsSparseMatrix::update` processes the entering column's entries in
column order: for each entry in row `r` it decrements `p_end[r]`, finds the
slot holding the entering column in row `r`, and swaps index and value with
the slot at the new partition end. It then processes the leaving column the
same way with an incremented partition end.

With strictly ascending row indices in every column (the cutoff-eligibility
property `hasOrderedFiniteColumns()`), a column occurs at most once in each
row, so each (row, column) pair occupies exactly one row-wise slot. The
linear scan finds that unique slot whatever its position; the map names it
directly. The positioned update uses the same loop order, the same partition
end arithmetic and the same swaps, so every intermediate and final layout,
including value bits, equals the scanning update's. No floating-point
arithmetic is involved.

## Maps and their maintenance

Three `HighsInt` arrays of length `nnz`:

- `ar_slot_of_entry_[e]`: current row-wise slot of column-wise entry `e`;
- `ar_entry_of_slot_[k]`: column-wise entry currently held by slot `k`;
- `ar_full_entry_[k]`: column-wise entry of slot `k` in the canonical
  (ascending column) row copy kept by `HBS_EKK_AR_REPARTITION`.

The build is O(nnz + n): canonical rows are visited in ascending row order,
so a per-column cursor names each canonical slot's entry (the build checks
`a.index_[entry] == row` and that every column's cursor ends exactly at its
column end); a per-row scatter then maps the current partitioned slots, so
the maps can be built at any pivot of a retained matrix. Each swap of
the positioned update exchanges the two slots' entries and updates both
entries' slots. `repartitionRetainedRowwiseMatrix()` writes each dirty row
from the canonical copy and writes the maps for the rewritten slots from
`ar_full_entry_`, so basis reinstalls keep the maps without an O(nnz)
rebuild.

The maps are used only while `arPositionsUsable()` holds: built and not
invalidated, cutoff-eligible matrix, `arRetainedMatches()` (matrix epoch,
generation, scaling space and dimensions unchanged since the retained build)
and consistent array sizes. Any other pivot runs the scanning update and
drops the maps until the next retained build. `clear()`, a build without
retention (`HBS_EKK_AR_REPARTITION=0`) and a nonfinite matrix also drop them.
Unordered or nonfinite matrices (for example enigma's and rndgraph's node
LPs) never build maps; their pivots are counted as fallbacks.

Memory: 12 bytes per nonzero with 32-bit `HighsInt`, per `HEkk` that has a
retained row matrix, in addition to the 12 bytes per nonzero of the canonical
copy. On xuLarge1000 (1.27M nonzeros) this is about 15 MB per resident LP.

## When the maps are built

Building the maps costs about as much as 12 scan steps per nonzero (about
5 ns per nonzero against 0.5 ns per scan step on xuLarge1000), and a
positioned entry costs a few random accesses where a short-row scan costs a
few sequential compares. A first version that built the maps with every
retained matrix was faster on dense trees but slower on the root cut loop of
xuLarge1000 (seven full builds for 193 pivots: replay CPU +15%) and doubled
the per-pivot update cost on drayage, whose rows hold about seven entries.

The gate therefore follows a ski-rental rule per retained matrix. Until the
maps exist, a counting copy of the scan (`countingArUpdate`, the same loops
and swaps as `HighsSparseMatrix::update`) accumulates the slots visited and
the entries moved since the matrix was retained (repartitions keep the
count). The maps are built after a pivot once the visited slots reach
`kArPositionBuildScanFactor = 12` times the nonzeros and average at least
`kArPositionMinScanPerEntry = 32` per entry; from then on every pivot is
positioned. The rule depends only on the layout history, which is identical
for every kernel, so it cannot change a pivot; it only decides which of
three bitwise-equivalent kernels runs.

## Diagnostics

`HBS_EKK_AR_POSITION_UPDATE=0` restores `HighsSparseMatrix::update` (no maps
and no counting). `HBS_EKK_AR_POSITION_UPDATE_SHADOW=1` checks every
structural pivot that uses the positioned or counting kernel: it applies
`HighsSparseMatrix::update` to a copy of the previous layout and compares `start_`, `p_end_`, `index_`
and `value_` with `memcmp`. With the gate off the shadow builds the maps at
once, so every pivot of a retained eligible matrix is compared. A mismatch
keeps the scanning result and drops the maps; with the gate off the published
layout is therefore always the scanning update's. The process prints a summary to stderr (map builds, refusals,
fallback pivots, checks, layout mismatches). The shadow copies the whole row
matrix on each pivot and is not throughput evidence.

Trace version 10 records per-record `updateMatrix` calls and time
(`ar_update_s`, nested in `factor_update_s` for dual pivots), positioned
updates, fallbacks (gate on, matrix not eligible), counting-scan steps and
entries, map builds, refusals and build time, and shadow checks, mismatches
and time. The header records the gate and its shadow; replay
refuses a changed gate unless `--allow-ar-position-change` is given. Versions
1-9 remain readable.

## Tests

`check/TestLpSolvers.cpp` drives `updateMatrix` through 300 pseudo-random
pivots (structural and logical, entering and leaving) with a basis reinstall
and repartition in between, against a reference matrix updated by
`HighsSparseMatrix::update`, comparing layouts bitwise after every pivot. It
checks the lazy build (long rows build once the scans pay, a banded matrix
with two-entry rows never builds), positioned updates, fallbacks and shadow
counts under each gate setting, unordered-matrix refusal, and, in release
builds, a deliberately corrupted map: the shadow detects it and falls back to the scanning layout,
and without the shadow the corrupted layout differs from the reference (the
comparison is live). `hbs_ekk_ar_position_lp_unit_shadow` and
`hbs_ekk_ar_position_lp_unit_off` run all `[highs_lp_solver]` cases with the
shadow and with the gate off. `hbs_ekk_ar_position_integration` requires
identical full-solve status, bounds, nodes, LP iterations and ticks for gate
on, off and shadow on `bmilplib_110_10`, nonzero shadow checks with no
mismatch, positioned updates without fallback in a captured trace, and the
replay gate guard.
