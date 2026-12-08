# Positioned row-matrix partition update

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](../untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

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

The positioned update (unconditional since 2026-10-20; formerly behind a
default-on switch) finds the same slot through a map
from column-wise entry to row-wise slot, and performs exactly the original
swaps. It changes neither the matrix layout nor any pivot.

## Why the layout is bitwise identical

`HighsSparseMatrix::update` processes the entering column's entries in
column order: for each entry in row `r` it decrements `p_end[r]`, finds the
slot holding the entering column in row `r`, and swaps index and value with
the slot at the new partition end. It then processes the leaving column the
same way with an incremented partition end.

With unique (row, column) entries, a column occurs at most once in each
row, so each pair occupies exactly one row-wise slot. Original CSC row
indices need not be sorted; duplicate entries are explicitly refused. The
linear scan finds that unique slot whatever its position; the map names it
directly. The positioned update uses the same loop order, the same partition
end arithmetic and the same swaps, so every intermediate and final layout,
including value bits, equals the scanning update's. No floating-point
arithmetic is involved.

## Maps and their maintenance

Three `HighsInt` arrays of length `nnz`:

- `ar_slot_of_id_[id]`: current row-wise slot of an entry identity;
- `ar_id_of_slot_[k]`: identity currently held by slot `k`;
- `ar_position_static_map_`: translation between CSC positions and canonical
  full-row positions.

The identity mode is fixed when a matrix is retained. At an average row
length of at least 128 (`kArPositionRowIdMinRowLength`), identities are slots
in the ascending-column full row copy kept for repartitioning.
The static map translates CSC entries to those identities; dynamic maps stay
within each row's contiguous range through pivots and restores. Shorter-row
matrices keep CSC identities, giving pivots a direct lookup; their static map
translates canonical positions to CSC identities for repartition. The 128
threshold is a local performance heuristic selecting equivalent representations,
not a correctness condition or an additional user option.

The build is O(nnz + m + n): a cursor for each row names the next canonical
slot as the original columns are visited in ascending column order. The
builder checks its column, coefficient bits and final row cursor, regardless
of the original CSC row ordering. A per-row column scatter then maps the
current partitioned slots, so maps can be built at any pivot of a retained
matrix. Each swap exchanges the two slots' entries and updates both entries'
slots. Repartition writes each dirty row from the canonical copy and updates
the inverses only where identities changed. Long-row matrices use canonical
positions directly, avoiding CSC-order scattered writes and static-map reads
during restore. Basis reinstalls keep the maps without an O(nnz) rebuild.

The maps are used only while `arPositionsUsable()` holds: built and not
invalidated, finite duplicate-free matrix, `arRetainedMatches()` (matrix epoch,
generation, scaling space and dimensions unchanged since the retained build)
and consistent array sizes. Any other pivot runs the scanning update and
drops the maps until the next retained build. `clear()` and a nonfinite
matrix also drop them.
Nonfinite matrices and duplicate (row, column) entries never build maps;
their pivots are counted as fallbacks. Position-map eligibility is separate
from ordered row PRICE: an unordered matrix still refuses row PRICE, whose
summation-order contract is unchanged.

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

Test-only scanning oracles compare every generated update
and restore layout with the original kernel, and deliberately corrupted maps
prove those comparisons detect disagreement. There is no production shadow
mode, row-matrix copy or process-wide comparison summary.

Trace version 10 records per-record `updateMatrix` calls and time
(`ar_update_s`, nested in `factor_update_s` for dual pivots), positioned
updates, fallbacks, counting-scan steps and entries, map builds, refusals and
build time. Map construction may be inside `ar_update_s`; do not sum inclusive
timers. The header slot of the removed position gate is reported and ignored
on replay. Versions 1–9 remain readable.
Three retired development-diagnostic scalar slots and one header string stay
reserved/zero in version 10, and are read/discarded for old traces, preserving
its existing binary layout without runtime shadow code or a shadow option.

## Why this lever

Chosen from a re-profile of draft PR #19 (`d9640754e4`) on four instances,
`-t 300 -j 1 -r lp-lp --highs-option mip_max_nodes=300`, local Mac, machine
load 15-80 from unrelated jobs. Shares are of `HighsTreeSearchDriver::run`
samples (macOS `sample`, 1 ms); inner items are inclusive within their
group and overlap.

| Tree share | xuLarge1000-1 | drayage-25-23 | OR30x250-0.25_6 |
| --- | ---: | ---: | ---: |
| Main node LP | 45.5% | 75.3% | 38.7% |
| - `updateMatrix` row scans | 8.4% | 0.1% | 0.8% |
| - `computeDual` (after #19) | 9.7% | 2.0% | 1.6% |
| - exact cutoff / infeasibility proof | 5.1% / 4.4% | 0 / 0 | 0 / 0 |
| - `initialiseForSolve` (of which repartition / random vectors) | 4.7% (3.6% / 0.2%) | 1.4% (0.1% / 0.6%) | 1.7% (0 / 0.8%) |
| - dual iterations (CHUZR, CHUZC, FTRAN incl. DSE, updates) | 18.4% | 65.6% (DSE FTRAN 19.9%) | 27.7% |
| λ-cleanup auxiliary LP | 11.7% | 21.9% | 23.0% |
| λ-probe pins (domain propagation) | 20.3% | 0.3% | 35.1% |
| Domain backtrack and bookkeeping | 17.3% | 0.5% | 1.6% |

enigma-0.500000's tree (0.04 s) is too short to sample: node LP 17 ms and
λ-cleanup 16 ms by `BEERS_NODE_PROFILE`; its node LPs have unordered columns.

The two candidates named before the profile had little removable time:

- Applying changed bounds incrementally in `initialiseForSolve` could remove
  at most its own bound/cost/infeasibility work, 0.3-0.6% of tree time; the
  rest is repartition (already incremental), factor setup and random-vector
  regeneration, which advances the RNG and is trajectory-relevant.
- The λ-cleanup DSE hypothesis was refuted (see
  [measured negatives](../measured_negatives.md)): every warm aux solve is dual
  simplex with weights present at entry. Aux cost is ordinary dual pivoting
  (5-53 µs per iteration) plus, on drayage, an unscaled cleanup re-solve.

The row scans of `updateMatrix` were the largest trajectory-preserving item:
8.4% of the whole xuLarge1000-1 MIP solve (root probing included) and 10.2%
of its tree with the λ-cleanup share.

## Measurements before the review follow-ups

Local Mac, pin `d9af09edf7`, machine load 14-40 from unrelated jobs; not a
benchmark claim.

Identity, gate ON/OFF/shadow, same binary: xuLarge1000-1, drayage-25-23,
OR30x250-0.25_6, enigma-0.5, interdiction55-10, general20-20-10-20-20-4,
rndgraph-25_1-3-3_002, bmilplib_410_8, xuLarge600-1 (`lp-lp`) and T1-6-2
(`mip-lp`) agree on status, primal and dual bound, nodes, LP iterations,
synthetic ticks and λ-cleanup calls and iterations, with 387,704 shadow
comparisons and no mismatch. drayage is the exception in totals only: its
residual heuristic wall budgets bite under this load, so total LP iterations
and λ-cleanup calls move between repeated runs of the same arm (an OFF/OFF
pair differed exactly as ON/OFF pairs did), while its 238 node-LP calls and
432.366 iterations per call are identical in every run. Replays of a trace
captured with the gate on give identical outcome digests and zero
mismatches with the gate off on all four instances.

Replay, five alternating ON/OFF pairs per trace, median thread CPU seconds
(range):

| Trace, group | ON | OFF | ratio | `updateMatrix` s ON / OFF |
| --- | ---: | ---: | ---: | ---: |
| xuLarge1000-1 warm (80) | 0.252 (0.250-0.276) | 0.290 (0.280-0.309) | 0.87 | 0.037 / 0.086 |
| xuLarge1000-1 restore (30) | 0.622 (0.586-0.649) | 0.620 (0.589-0.635) | 1.00 | 0.012 / 0.068 |
| xuLarge1000-1 resident aux (9) | 0.375 | 0.380 | 0.99 | 0.009 / 0.008 |
| OR30x250 warm (305) | 0.364 (0.346-0.384) | 0.386 (0.365-0.397) | 0.94 | 0.005 / 0.014 |
| drayage-25-23 warm (160) | 5.68 | 5.79 | 0.98 | 0.021 / 0.022 (maps never built) |
| drayage-25-23 restore (78) | 17.02 | 17.17 | 0.99 | 0.060 / 0.053 |
| enigma-0.5 warm (232) | 0.0128 | 0.0133 | 0.97 | ineligible (unordered) |

On restore solves the saved scans (56 ms) are paid back by keeping the maps
through each repartition (`row_partition_s` about +60 ms over 30
repartitions, which rewrite almost every row of xuLarge1000). Skipping
unchanged slots trimmed this only slightly. The resident auxiliary group (root
cut loop) never builds maps under the build rule.

Native full solves, four alternating ON/OFF pairs, medians (ranges):

| Instance | node-LP s ON / OFF | λ-cleanup s ON / OFF | process user CPU s ON / OFF |
| --- | ---: | ---: | ---: |
| xuLarge1000-1 | 0.845 / 0.948 (0.831-0.866 / 0.857-0.988) | 0.307 / 0.353 | 13.24 / 14.09 (13.15-13.27 / 13.90-14.21) |
| OR30x250-0.25_6 | 0.482 / 0.535 | 0.384 / 0.405 | 2.58 / 2.60 |
| drayage-25-23 | 25.84 / 25.67 | 12.67 / 12.32 | 43.57 / 43.81 |
| enigma-0.5 | 0.024 / 0.027 | 0.023 / 0.024 | 0.12 / 0.12 |

xuLarge1000-1's whole-process CPU is 6% lower with non-overlapping ranges
(root probing benefits too); its branch-and-bound wall time did not move
measurably under this load (3.95 / 3.83 s, ranges overlap). OR30x250 and
enigma differences are within their ranges; drayage keeps the scan, as
intended. A first, eager version built the maps with every retained matrix:
it was 15% slower on xuLarge1000's root cut loop replay and doubled
drayage's per-pivot update time, which led to the build rule.

## Tests

`third_party/highs/check/TestLpSolvers.cpp` drives the positioned and counting updates through
pseudo-random structural/logical pivots and basis restores, against the
original `HighsSparseMatrix::update`, comparing layouts bitwise after every
pivot. Tests check lazy map builds, short-row scans, ordered and unordered
unique columns, duplicate/nonfinite refusal, same-nnz coefficient edits,
scale/unscale transitions, and the inverse-map bijection immediately after
repartition. In release builds a deliberately corrupted map produces a
layout disagreement that the test-local comparison detects. The production
library carries no copy/compare fallback for this development instrument.

`beers_ekk_ar_position_lp_unit_maps` and `beers_ekk_ar_position_lp_unit_off` run
all LP-solver unit cases with the map gate explicitly on and off.
`beers_ekk_ar_position_integration` requires full-solve ON/OFF/capture agreement
on status, bounds, nodes, LP iterations and ticks, counting or positioned work
in capture/replay, strict zero replay mismatches, and the independent gate
refusal. The small `bmilplib_110_10` resident LP uses counting, while the
large direct cases prove positioned updates occur. The optional
`--require-positioned` integration check requires both map construction and
positioned updates for fixtures known to amortize the build.

## Review hardening

The integration replay test now requires successful ON/OFF replay exits and
zero source/replay status or optimal-objective mismatches, in addition to
matching outcome digests. Only the deliberate metadata-refusal call may fail.
Focused lifecycle cases apply real same-nnz coefficient edits and nontrivial
scaling/unscaling after maps exist, then rebuild and compare subsequent
pivots with the original scanning update. A malformed partition referring to
an empty column is refused before the map builder indexes its scratch-derived
entry. The tiny proof-rowmax timing test uses its work counter to prove the
operation ran and permits a zero elapsed clock tick.

## Unordered column storage

`ar_position_eligible_` is established once per retained matrix. Already
ordered finite columns qualify directly; otherwise the merged canonical
rows must have strictly increasing column indices. This rejects duplicates
without sorting or modifying the original CSC arrays. The position builder
uses a row cursor and verifies coefficient bits against the canonical copy.
An independent column-sized scatter buffer avoids stale row-cursor values.
The three persistent nnz maps are unchanged in size; transient build scratch
uses O(m + n) indices. Existing epoch/generation/scale checks remain active.
This extends map applicability; it does not weaken either PRICE ordering guard.

## Row-local map identities

The original maps identified entries by CSC position. During a dense basis
restore this scattered inverse-map writes across columns, largely cancelling
the saved pivot scans. Canonical row identities keep restore writes local,
but add a dependent lookup to each pivot entry. A universal canonical-id
experiment (`76711277fc` versus `ddf8a95d3a`, five alternating local replay
pairs) reduced xuLarge1000-1 restore repartition time by about 30%, while
roughly doubling OR30x250's warm positioned-update time (8.7 ms to 17.0 ms).
It is therefore not the universal layout: the final implementation selects
canonical ids only for long-row matrices, and keeps direct CSC ids otherwise.

The number and sizes of persistent arrays remain unchanged. Tests explicitly
exercise both representations, including unordered CSC, empty columns,
300 generated pivots, immediate post-restore inverse-map checks and
a corrupted-map negative control. Warm and restore timing must be evaluated
separately because their lookup and memory-access costs differ.

## Final follow-up validation

The final hybrid and production-shadow removal passed a local CMake Release
build, all 123 selected bilevel/C API CTests, the complete ordinary HiGHS
suite (1,771,671 assertions in 355 cases), and the LP suite with
the row repartition switched off (3,266 assertions in 36 cases). The registered
ON/OFF cases and strict trace integration passed. V10 tests also replay
nonzero retired diagnostic fields, and versions 1–9 remain covered. Larger
strict replay and native controls are reported separately from these tests;
aggregate throughput and out-of-sample threshold tuning remain open.

The final source pin `0afdea849e` was compared serially with `ddf8a95d3a`
(unordered support, original CSC identities) on the same four accepted V10
captures. Five alternating pairs each for xuLarge1000-1, OR30x250-0.25_6 and
enigma-0.5, two for drayage: all 34 replays exited successfully, had zero
source/replay status or optimal-objective mismatches, and shared each trace's
per-call outcome digest. Binaries and private libraries were hash-pinned and
their loaded library paths checked. No competing task build or solve ran.

| Replay group | Baseline / final median CPU seconds | Final / baseline |
| --- | ---: | ---: |
| xuLarge1000-1 warm | 0.2863 / 0.2903 | 1.014 |
| xuLarge1000-1 restore | 0.6772 / 0.6530 | 0.964 |
| OR30x250 warm | 0.4267 / 0.4052 | 0.950 |
| OR30x250 restore | 0.03884 / 0.03669 | 0.945 |
| enigma warm / restore | 0.01516 / 0.01615; 0.01045 / 0.01088 | 1.065 / 1.042 |
| drayage warm / restore | 6.027 / 6.229; 18.019 / 18.363 | 1.033 / 1.019 |

The targeted dense restore repartition timer fell from 0.1340 s to 0.09785 s
(0.730x; baseline range 0.1288–0.1843, final 0.08029–0.10277). OR warm update
time was 6.55 ms to 5.55 ms, avoiding the universal row-id experiment's
regression. Enigma and drayage did not build position maps. Other CPU ranges
overlap; these loaded arm64 Mac controls (1-minute load 25–29) establish the
local restore improvement, not aggregate or cross-platform solver speedups.
The thresholds remain in-sample heuristics. Records and pin manifests live in
the evaluation task's `scratchpad/ar-position-followups-20261015` directory.
