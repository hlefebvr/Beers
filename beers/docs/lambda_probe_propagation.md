# Lambda-probe propagation cost

The lambda-side node probe (`bilevel_lambda_probing`, `beers/mip/HighsLambdaProbe.cpp`)
tentatively sets `lambda_i <= 0` for each candidate pair, propagates, and
backtracks. Its gates (deep gate, yield gate, exploration backoff) count
deterministic work: `HighsDomain::getScanWork` (the matrix entries of
activity updates plus the entries of every row and cut `propagate()`
scans, each complementarity pair examined weighted as 7 entries;
`getPropWork`, which counts a scanned row and a pair as one unit each,
until 2026-11-15) and one unit per pair scanned. Any change to the
deductions, their order, the rows queued or the work counted can therefore
move a gate decision, a pin and the whole tree. The changes recorded here
remove only work whose result is known in advance; deductions, domain stack
contents, capacity thresholds, queues and every work counter stay bit for
bit those of the original code. None of them has an off switch (the
switches of 2026-10 were retired on 2026-11-14 with their off arms never
exercised by a campaign); the two shadows below remain as the identity
oracle of ctest `beers_lambda_probe_propagation_identity`.

## Where the probe's time went (2026-10-15, Mac, `-j 1 -r lp-lp`, 300-node cap)

Temporary counters around the probe phases and inside `propagate()` (not
committed), plus macOS `sample` of the whole run. Times are probe-internal
shares; absolute values were taken under heavy machine load.

| | xuLarge1000-1 | OR30x250-0.25_6.dat-50 | interKP-300-100-2-1 |
|---|---|---|---|
| probe share of `evaluateNode` (sample) | 17 % | 42 % | 6 % of B&B |
| candidates / tier-1 / shallow / deep / pins | 561 / 0 / 561 / 501 / 4 | 21305 / 0 / 21305 / 20893 / 0 | 32378 / 7598 / 24780 / 3865 / 13015 |
| row propagation (`propagateRowUpper/Lower`) | 64 % | 56 % | 16 % |
| applying deductions (`changeBound` activity updates) | 6 % | 23 % | 45 % |
| backtrack (undo activity updates) | 5 % | 17 % | 13 % |
| candidate scan (`complementarityPairValue`) | 11 % | 1 % | 13 % |
| rows propagated / avg row length | 93.5k / 365 | 1.14M / 17 | 90k / 3 |
| rows with at least one deduction | 31 % | 50 % | 55 % |

Findings:

- Every propagated row is a dual-block row (stationarity, dual boxes, SD):
  the probe changes only dual columns, so primal rows are never queued.
- The cascade is two levels deep: `lambda_i <= 0` queues the stationarity
  rows of its column (a star: one shared dual feeds hundreds of rows), their
  deductions queue one more round, and that round deduces nothing further.
  About 90 % of the OR30 candidates queue no row at all and cost almost
  nothing.
- Inside a propagated row almost no entry can move: of the entries examined
  with no infinite contribution, 93 % (OR30) to 99.6 % (xuLarge1000-1) have a
  range smaller than the row's slack, so `adjustedUb/Lb` rejects them after
  the double-double arithmetic.
- `recomputeCapacityThreshold` rescans every propagated row after the
  propagation scan (inlined into `propagate()`; 19 % of the probe on OR30
  once the pre-test removed the arithmetic).
- On xuLarge1000-1 the scan computed the row activity of every row pair
  before testing the dual value, which rules most pairs out.
- One-off: the first `propagate()` of a fresh `HighsSearch` domain
  value-initializes the `2 * nnz` deduction buffer (7 % of xuLarge1000-1's
  probe samples). It is paid once per domain and was left alone.
- Backtrack is the reverse activity update of every deduction. Restoring
  saved activities instead would not be bitwise identical (HighsCDouble
  `a + d - d` need not return `a`, and the reverse update raises capacity
  thresholds that a restore would not), so it was not pursued.

## The changes

### Range pre-test in `propagateRowUpper/Lower`

With no infinite contribution, entry `j` of a row with slack `S` (rhs minus
minimal activity, or maximal activity minus lhs) can only move its column's
bound by `S / |a_j|`, starting from the bound that gives its extreme
contribution. When that move covers the whole range (`ceil(ub) - floor(lb)`
for integral columns), the candidate bound lands on or beyond the opposite
bound: `adjustedUb` gives `floor(bound + feastol) >= ub` (integral) or
`bound >= ub` (continuous) and rejects it; `adjustedLb` symmetrically. A
continuous move must also exceed `epsilon`, so the snap to the old bound
cannot turn it into an accepted change. The test runs in double with a
margin of `1e-12` times the magnitudes involved (rhs, activity,
`|a_j| (|lb| + |ub| + 1)`), three orders of magnitude above the rounding of
any step of the double and HighsCDouble paths, and rejects NaN and inverted
bounds. A skipped entry is one the full loop would not have emitted, so the
output array is identical in content and order. `prop_work_` counts rows,
not entries, and is unchanged. The function is shared by model rows and cut
rows, inside and outside the probe, and by plain MIPs.

`BEERS_PROP_ROW_SKIP_SHADOW=1` evaluates the test without skipping and counts
entries it would have skipped that the full computation accepted.

### The relative-improvement clause of the pre-test (2026-10, no switch since 2026-11)

For a continuous column with two finite bounds `adjustedUb` / `adjustedLb`
accept a candidate only if it improves the bound by at least 30 % of the
range: `(ub - bound) / (ub - lb) >= 0.3` (upper) or
`(bound - lb) / (ub - lb) >= 0.3` (lower).  The candidate sits
`slack / |a_j|` from the opposite bound, so a move above `0.7 (ub - lb)`
leaves less than 30 %.  The clause skips an entry when the margin-reduced
slack `s` (the same `s` as above) satisfies `s > |a_j| epsilon` (no snap to
the opposite bound) and `s > 0.7 (1 + 1e-9) |a_j| (ub - lb)`: the true
relative improvement is then below `0.3 - 7e-10`, far outside the rounding
of the double quotient that `adjustedUb/Lb` compare against 0.3.  Integral
columns and columns with an infinite bound keep the range test only.  On
OR10x250-0.50_2.dat-50 (seed 0) it cut the probe's entries that reach the
HighsCDouble path from 17.4M to 12.5M; the shadow (which evaluates the whole
test) found 0 mismatches in 1.12G tests over the ten instances of that
measurement.

### The one-infinity pre-test (2026-10, no switch since 2026-11)

A side with exactly one infinite contribution can deduce only on that entry:
its column's bound on the side of the infinite contribution is infinite, so
the candidate `c = (side - finite activity) / a_j` tightens the opposite
bound. **Contract:** the entry is skipped only when `adjustedUb` /
`adjustedLb` would reject `c`. An upper-bound candidate is rejected when
`c + 1000 feastol >= ub` (continuous; `lb` is `-inf`, so neither the snap nor
the relative rule applies first) or `floor(c + feastol) >= ub` (integral),
which `c >= ceil(ub) - feastol` guarantees; a lower-bound candidate
symmetrically. `c` is evaluated in double from the renormalized activity, and
the margin of `1e-12` times `(|side| + |activity|) / |a_j|`, `|c|`, the bound
and 1 is orders of magnitude above the rounding of that evaluation, of the
HighsCDouble candidate and of the comparisons in `adjustedUb/Lb`. The sole
deduction such a side can make is therefore emitted exactly when it was
before. `BEERS_PROP_ROW_SKIP_SHADOW` shadows it with the range pre-test
(`[prop-row-inf-skip-shadow]`; skips 89-100 % of tested candidates, 0
mismatches on six pair-tree instances).

### The infinite entry of a one-infinity side (2026-10-25)

A constant since the landing cleanup (the knob `BEERS_PROP_ROW_INF_SKIP` was
removed with its off arm).

A side with exactly one infinite contribution can only deduce on that
entry: its column's bound on the side of the infinite contribution is
infinite, and the candidate `c = (side - finite activity) / a_j` tightens the
opposite bound.  On the stationarity rows of the pair model this is the
dominant case (OR30x100-0.50_10.dat-50, seed 0: 72M one-infinity sides per
solve, almost all on the lower side, against 67.6k accepted deductions), and
each candidate paid the full HighsCDouble quotient plus `adjustedLb/Ub`.
The pre-test skips the candidate when an upper-bound candidate satisfies
`c >= ub - 1000 feastol` (continuous; the column's lower bound is `-inf`, so
neither the snap nor the relative rule applies first and `adjustedUb` rejects
`bound + 1000 feastol >= ub`) or `c >= ceil(ub) - feastol` (integral:
`floor(c + feastol) >= ub`), and a lower-bound candidate symmetrically with
`c <= lb + 1000 feastol` or `c <= floor(lb) + feastol`.  `c` is evaluated in
double from the renormalized activity; the margin is `1e-12` times
`(|side| + |activity|) / |a_j| + |c| + |bound| + 1`, orders above the
rounding of that evaluation, of the HighsCDouble quotient and of the
comparisons in `adjustedUb/Lb`.  A side's single deduction is therefore
emitted exactly when it was before.  The test runs with the range pre-test
and is shadowed with it:
`BEERS_PROP_ROW_SKIP_SHADOW=1` also prints
`[prop-row-inf-skip-shadow] tests / would-skip / mismatches`.  Shadow,
seed 0: 0 mismatches; it skips 98.9 % (OR10x250-0.50_2), 98.4 % (OR5x500),
88.9 % (OR10x500-0.50_6), 93.3 % (general30-30-20-20-20-2) and all of
interKP-500-100-2-2's tested candidates.  5-seed panel (6 instances, 30
seed pairs, all trees identical): probe time OR 0.91-0.96, B&B sgm 0.989.

### Activity updates: per-column parts evaluated once (2026-10-24, no knob)

`updateActivityLbChange` / `updateActivityUbChange` evaluated
`computeDelta` and `updateThreshold*Change` per matrix entry, although only
the entry's coefficient varies: the case split on infinite bounds, the
HighsCDouble difference `newbound - oldbound` and `boundRange` of the
column's new range are now evaluated once per call (`BoundMoveDelta`,
`movethreshold`).  Per entry the same counter step, the same product
`base * val` and the same `max(threshold, |val| * range, feastol)` are
computed, so every activity and threshold is bitwise the old one.  Forward
updates and the probe's backtracking both run through these loops.

### Capacity threshold in the propagation scan

After `propagateRowUpper/Lower`, `propagate()` called
`recomputeCapacityThreshold(row)`, a second scan of the same row with the
same column bounds (the scans are const; deductions are applied afterwards).
The first full scan now evaluates the same expression
(`max({cap, |a| * boundRange(ub, lb, feastol, type), feastol})` over unfixed
columns, starting at `-feastol`) in the same entry order, so the stored
value is bitwise the recomputed one. Rows where both sides have more than one
infinite contribution are not scanned and keep the separate pass. Cut rows
are unchanged.

`BEERS_PROP_FUSED_CAPACITY_SHADOW=1` recomputes after every fused scan, keeps
the recomputed value and counts bitwise differences.

### Both sides of a row in one scan (`propagateRowBoth`, no switch since 2026-11)

The dual-block rows are mostly equalities (stationarity), and a queued
equality usually propagates both sides: `propagate()` then read the row
twice, once per side.  `propagateRowBoth` reads it once and runs both sides'
per-entry code on the same column bounds.  The deductions of a scan are only
applied after the whole round's scan, so neither side sees the other's
output; the upper side writes to `boundchgs[0, nup)`, the lower side to
`boundchgs[Rlen, Rlen + nlo)`, moved down to `nup` afterwards, which is
where `propagateRowLower` would have written them.  The capacity threshold
is requested exactly when the separate upper call would have requested it
(at most one infinite contribution on the minimal-activity side) and is the
same expression over the same entries in the same order.  The activity
renormalizations and side conditions are evaluated in the original order.
Rows with more than one infinite contribution on a side, and every row while
a shadow runs, keep the separate calls; the shadows therefore check the
one-scan path against the per-side scans (`beers_lambda_probe_propagation_identity`
compares the shadow arms with the default arm).

### Anchored scans of long rows (2026-10)

A model row of at least 1024 entries whose scanned sides each have exactly
one infinite contribution deduces only on those entries, yet the full scan
walked the whole row for them and for its capacity threshold (on
sp98ic_0_100 one 11405-entry row took 96 % of the probe's scanned entries
and never deduced anything). For such a row the domain keeps, per anchor
state (stack size `q`, taken just below the last branching), the row's
capacity threshold, a witness column (an unfixed entry attaining it) and its
infinite contributions per side (`HighsDomain::AnchoredRow`). **Contract:** a
later scan at stack size `T`, with the stack never below `q` in between,
differs from the anchor state only in the columns of `stack[q, T)`. The
threshold is the anchor's maximum extended by those entries (a maximum, so
exact and order-free, while the witness is not among them), and the single
infinite entry of each scanned side is found among the anchor's and those
entries and handed to `propagateRowUpper` / `propagateRowLower` as a
one-entry row, which runs that entry's code of the full scan. Anything else
(no valid anchor, the witness changed, more than two infinite entries at the
anchor, a candidate count other than one, a delta walk over a quarter of the
row) scans the row in full and re-anchors it. The contract holds only while
every bound write goes through the domain-change stack (`doChangeBound`),
which is also what lets an anchor survive `backtrack()` to an empty stack.
`BEERS_PROP_ROW_ANCHOR_SHADOW=1` compares every anchored lookup with a full scan
(`[prop-row-anchor-shadow] lookups / mismatches`; assert-enabled builds always
check); ctest `beers_policy_gate_anchor` runs it on nexp-150-20-8-5_0_100
(300 nodes, every lookup equal, solve unchanged). sp98ic_0_100 at 300 nodes:
8553 lookups, 0 mismatches.

### Reuse of the last candidate scan (2026-10)

With the dual-side pre-filter (below), the probe records the pairs a candidate
scan left open and watches the domain-change stack (`HighsDomain::
watchStack`). **Contract:** while `stackWatchIntact()` holds, the domain is the
scanned one plus later stack entries, each of which only tightens a bound, so
a pair the scan ruled out by a tightness rule (dual at zero, primal side
closed) is ruled out again; the next scan visits only the recorded open
pairs, and the candidates and their order are those of a full scan. The
watch is void once the stack shrinks below its position or is rewritten. The
probe counters and fingerprint of `BEERS_LAMBDA_PROBE_STATS` were unchanged by
it in the identity arms of 2026-10 (pre-filter off against on).

### Survivor skip (2026-11, constants)

A candidate that survived a deep probe at an ancestor carries a mark (its age
in generations, 1..250). **Contract:** in a descendant (its domain-change
stack extends the stack the marks were set at), while deep probing is costly
here (mean deep work per deep probe >= 700 scan units, 128
getPropWork units before 2026-11-15), a marked candidate is not probed
and keeps its mark, aged by one; in a node's re-evaluation after a pin round
marked candidates are carried unchanged. A skipped candidate can only be a
missed pin, never a wrong one: the skip changes the search, not its
soundness. `[lambda-probe-stats]` counts the skips (`survivor-skips`), and
ctest `beers_policy_gate_survivor` requires them on OR10x100-0.50_10.dat-50
(general20-20-20-20-20-2 until the 2026-11-15 unit change, where it no longer skips).

### Activity-free candidate pre-filter

The candidate scan now tests the conditions that need no row activity first:
the clamped dual value, the dual column's upper bound and whether the pair's
primal side is still open in the node. It calls
`complementarityPairValue` (for a row pair, a pass over the row) only for
pairs that pass. Every condition is a skip in the original loop, so the
candidate list and its order are unchanged, and the work counter still adds
one unit per pair.

### Row-side fixpoint and stale capacity (2026-10-25, removed in the first pruning pass)

The opt-in `BEERS_PROP_ROW_FIXPOINT` (skip a row side none of whose inputs
changed since its last scan, by per-row dirty flags and a loosening epoch;
level 2 also a one-infinity side whose cached infinite entry cannot
tighten) was trajectory-identical but gained nothing outside the batch
drift, and its class-b companion `BEERS_PROP_ROW_STALE_CAP` was negative at
campaign scale.  Both were removed in the first pruning pass with their
template copies of the
row scans and activity updates; numbers in
[measured negatives](measured_negatives.md#lambda-probe-propagation-behaviour-levers-2026-10-25).

### Applying and undoing deductions (2026-10-25, measured, nothing shipped)

On the OR cells the probe's deductions fall mostly on dual columns that
appear in every stationarity row: on OR10x500-0.50_10 (seed 0) 88.9M forward
activity updates in probes touch 561M matrix entries, 72.6M of the updates
on length-1 columns and 0.84M on the dual columns of the follower rows
(about 500 entries each), which carry three quarters of the entries; OR30x100-0.50_10 43.0M updates /
247M entries.  Every probe update is a tightening; 384M entries call
`markPropagate` (155M queue the row, 113M find it queued), 33M touch a side
that cannot propagate.  47 % (OR10x500) and 29 % (OR30x100) of the forward
entries are undone before any scan of their row reads them.  By profile
(samples split by anatomy bucket), applying is 63 % activity updates (of
which the HighsCDouble arithmetic is about a sixth), 12 % `markPropagate`,
8 % `changeBound`, 6 % the apply loop, 4 % `doChangeBound`, 2 %
complementarity marks, 1 % objective propagation; undoing is 68 % activity
updates, 14 % `doChangeBound`, 7 % `backtrack`, 5 % complementarity marks.
No bitwise restructuring of the update loop moved it (two passes, a
branch-free side select), and a plain-double activity bounds what a
cheaper arithmetic can save at 1.2-1.8 % of B&B; see
[measured negatives](measured_negatives.md).

### Row-state layout for the activity updates (2026-10-31, measured, not built)

The probe apply/undo and node-queue round attributed the remaining apply /
undo cost to the row state of the long
dual columns being spread over eight arrays (two HighsCDouble activities, two
infinity counts, the capacity threshold, the queue flag, model and node row
bounds).  The probe row-layout study measured this before building anything:
a throw-away recorder
wrote real probe passes (a snapshot of the row state, then every activity
update with its bound move, the scans' queue clears, capacity writes and
renormalizations, and node row-bound changes), and a stand-alone replay ran
this file's update loop and `markPropagate` over them with the current arrays
and with 48-, 64- and 128-byte per-row records.  Every pass ended in the
solver's state, bit for bit, under every layout.

| (seed 0) | OR10x500-0.50_10 | OR5x500-0.50_3 | OR5x250-0.25_2 | OR30x500-0.50_5 |
|---|---|---|---|---|
| rows / row state | 1014 / 80 KB | 1009 / 80 KB | 509 / 40 KB | 1034 / 82 KB |
| per pass: updates / entries / distinct rows | 19.1k / 107k / 371 | 10.4k / 62k / 262 | 2.3k / 14k / 203 | 16.8k / 178k / 571 |
| entries on columns of length > 128 (17-128) | 73 % | 73 % | 76 % | 20 % (69 %) |
| current loop, cycles per entry apply / undo | 32-33 / 17 | 31-32 / 17-18 | 31-32 / 16-17 | 19 / 15 |
| best record (128 B, all fields), ratio of loop cycles | 0.855-0.926 | 0.845-0.928 | 0.849-0.947 | 0.895-0.944 |
| apply + undo in % of B&B; entry loop in % of it | 17 %; 58 % | 16 %; 63 % | 28 %; 60 % | 15 %; 53 % |
| best record's saving in % of apply + undo | 4.5-8.5 % | 4.6-9.8 % | 3.2-9.0 % | 3.0-5.6 % |

Evicting the caches before each pass changes nothing (the touched rows fit
in L1 / L2), and the ranges are build-to-build differences in inlining, not
in layout.  The decision threshold was 25 % of apply + undo; the layout was
not built.  What the entry loop spends its 15-33 cycles on is its own
dependent HighsCDouble update, the side and infeasibility checks and the
`markPropagate` call.

### Per-call bookkeeping of apply / undo (2026-10-31, bitwise, no knob)

The probe row-layout study left 37-47 % of the probe's apply + undo outside
the entry loop.  The probe call-bookkeeping round
measured it with a PC sampler on a `-g` build of the release code (same
code generation), the probe's apply and undo phases tagged, every sample
attributed through its inline chain (`addr2line -i`) to a source component,
plus counters per probe pass.  Seed 0, `-r lp-lp -j 1`, % of B&B:

| component | OR10x500-0.50_10 | OR5x500-0.50_3 | OR5x250-0.25_2 | OR30x500-0.50_5 | sento1 | pb6 |
|---|---|---|---|---|---|---|
| apply + undo | 15.8 | 15.5 | 25.9 | 13.4 | 10.3 | 7.4 |
| entry loop (of apply + undo) | 57 % | 56 % | 61 % | 58 % | 61 % | 60 % |
| `markPropagate` | 1.5 | 1.5 | 2.9 | 0.4 | 1.1 | 0.8 |
| per-call part of the updates | 1.7 | 1.6 | 2.4 | 1.2 | 0.7 | 0.5 |
| `changeBound` | 1.2 | 1.2 | 1.6 | 0.8 | 0.6 | 0.4 |
| `doChangeBound` | 0.9 | 0.8 | 1.0 | 0.5 | 0.4 | 0.4 |
| complementarity marks | 0.9 | 0.9 | 1.1 | 2.2 | 0.6 | 0.4 |
| `backtrack` | 0.5 | 0.5 | 0.5 | 0.2 | 0.3 | 0.2 |
| objective propagation | 0.3 | 0.3 | 0.5 | 0.3 | 0.2 | 0.2 |

Who reads what during a pass: the stack, reasons and previous bounds are
read by the pass's own `backtrack`; the queue by the next round; the
complementarity marks by `propagateComplementarity`, which runs inside deep
passes (5k-2.2M calls per run), so the forward marks are needed, but an
undo re-marks pairs that are still dirty unless such a call ran since the
entry was pushed (9-66 % of the undone entries marked nothing new); the
changed-column list is read by the next LP flush, and undoing never adds to
it (0 pushes); the node-queue key study's stack flags are set and cleared
within the pass and
read only when nodes are queued; no binary column is changed in a pass (0
implication calls) and the probe's domain has no cut or conflict pools.
Changes (each bitwise by construction; trees, LP iterations, probe
fingerprints and engine counters identical):

- `markPropagate`'s predicate is forced inline into the four loop sites of
  the activity updates (`markPropagateUnqueued`; the loops test the queue
  flag already), and it evaluates the side whose activity the update moved
  first, stopping at the first true side (both sides only read state).
  Replayed on the row-layout study's recorded passes (678 passes, end states
  identical): the
  loop takes 0.85-0.92 of its former cycles.
- The objective propagation's update is not called for a column without
  objective coefficient (a no-op there); the threshold range of an update
  is evaluated on the first entry that moves a capacity threshold (a
  tightening moves none); the cut-pool loop skips `deque::size()` when the
  deque is empty.
- `complMarkRowPairsForCol` reads a per-column list built with the
  adjacency (lam pairs, then each of the column's rows' pairs in matrix
  order: the walk's own sequence) instead of walking the column's rows
  (OR30x500: 14.6M rows per direction).
- `backtrack()` skips the complementarity marks of entries pushed after the
  last call that could clear dirty flags (`complMarksLivePos_`: the stack
  size when `propagateComplementarity` returns or the adjacency is rebuilt,
  lowered with the stack).  A shadow build checked every skipped undo
  (156M over 30 runs, 15 instances x 2 seeds): all of its pairs were
  dirty, and the per-column lists equalled the walk on all 1.29G calls.

Same-conditions census after the changes (seed 0, apply + undo, base -> new):
OR10x500 16.8 -> 15.1 s (0.896), OR5x500 0.923, OR5x250 0.899, OR30x500
0.902, sento1 0.962, pb6 0.937, sp98ic 0.942; markPropagate 1.56 -> 1.24 s,
per-call part 1.76 -> 1.36 s, objective propagation 0.37 -> 0.06 s,
complementarity marks 0.96 -> 0.66 s on OR10x500.  Concurrent panel (15
instances x seeds 0-4, two runs per code per seed, CPU-rotated, residual
noise 0.8 % per run; 150/150 trees identical): B&B 0.988 overall, OR cells
0.968-0.988 (OR5x250 0.968, OR5x500 0.975, OR10x500 0.977), interKP 0.977,
sento1 / pb6 / general30 / h80x6320d 0.985-0.988, controls 0.994-0.997,
sp98ic 1.003; 43 wins / 5 losses beyond 2 %.
Not built (ceilings under 1 % of B&B): folding `doChangeBound`'s column path
into `changeBound` / `backtrack` (its entry and exit are 19-31 % of a
component worth 0.8-1.0 %), a probe-local skip of the node-queue key
study's stack flags (0.3 %),
backtrack's `markPropagateCut` loop (0.1 %), the undo's changed-column test
(< 0.1 %).  `changeBound`'s own time is the first load of the column's
bounds; see [measured negatives](measured_negatives.md).

### Row scans of the large KKT models and the candidate scan (2026-10-31, bitwise, no knob)

The probe call-bookkeeping round left sp98ic_0_100's probe at 15-16 % of B&B
in row scans.  The probe row-scan round split
the scans by row (counters per scan: path, entries, deductions, capacity
outcome, identical inputs) and by component (the call-bookkeeping round's
sampler with two more
tags: the candidate scan and the tier-1 test).  Seed 0, `-r lp-lp -j 1`,
node caps as below; probe-side figures:

| | sp98ic (100k) | sp97ar (100k) | h80x6320d (40k) | OR10x500-0.50_10 | mod010-0.5 (40k) | nw04-0.1 (8k) | neos-686190 |
|---|---|---|---|---|---|---|---|
| probe passes | 917k | 2.6M | 3.2M | 630k | 2.2M | 921k | 626k |
| rows scanned per pass | 11.2 | 5.3 | 16.0 | 300 | 0.03 | 0 | 0 |
| entries per scan | 789 | 19 | 3 | 7 | 7 | 5 | 119 |
| deductions per scan | 0.58 | 0.49 | 0.67 | 0.57 | 0.65 | - | 0 |
| scans deducing nothing (entries) | 46 % (98 %) | 54 % (57 %) | 33 % (33 %) | 52 % (52 %) | 35 % | - | 100 % |
| largest row's share of entries | 96.3 % (len 11405) | 3.2 % | 0.1 % | 1.2 % | 16 % | - | - |

On sp98ic one unnamed 11405-entry row `>= 0` appended by the
reformulation took 96.3 % of the probe's scanned entries: 681k scans, 7.8G
entries, not one deduction, and 190k more scans (2.2G entries) in the tree.
Its lower side always had exactly one infinite contribution (the same
column every time, never changed by a pass), so only that entry could
deduce, yet the scan walked all 11405 entries -- two thirds of the time for
the capacity threshold, the rest for the infinite-contribution test.  Of
the 15.8 stack entries a probe pass adds (5.8 of them in that row), none
was ever the column attaining the threshold.  The other instances' scans
are short stationarity rows (the ground of the 2026-10-24 and 2026-10-25
rounds).  The candidate scan was
3.3 % (sp98ic) and 4.2 % (sp97ar) of B&B without `BEERS_LAMBDA_PROBE_STATS`
(with it, an atomic increment per ruled-out pair inflated it by a third):
11.4k / 15.2k pairs per evaluation, 99.5 % of the evaluations descending
from the previous one, and 86-93 % of the pairs ruled out by a rule a
tighter domain keeps (primal side at its bound 42-46 %, dual column's upper
bound <= feastol 44-47 %; the LP's zero dual value only 5-9 %).

Changes (each bitwise by construction; trees, LP iterations, probe
fingerprints and cleanup iterations identical):

- **Anchored scans of long one-infinity rows.**  For a model row of at
  least 1024 entries whose scanned sides each have one infinite
  contribution, the domain caches at an anchor state (stack size `q`, just
  below the last branching: a probe pass's tentative change, a node's
  branching) the capacity threshold, a witness column attaining it and the
  infinite entries per side.  A scan at stack size `T`, with the stack not
  below `q` in between, differs from the anchor only in the columns of
  `stack[q, T)`: the threshold is the cached maximum extended by those
  entries (`max` is exact and order-free, and the witness, an unchanged
  unfixed entry, keeps the cached value attained -- also when it is only
  the `feastol` floor), and each side's single infinite entry, found among
  the cached ones and the changed ones, runs through `propagateRowUpper` /
  `propagateRowLower` as a one-entry row, i.e. through that entry's code of
  the full scan.  The renormalizations are replayed in `propagate()`'s
  order.  No valid anchor, a changed witness, more than two infinite
  entries at the anchor, a candidate count other than one or a delta walk
  over a quarter of the row: full scan, then a re-anchor (the anchor
  bounds come from the stack's previous-bound records).  Anchors die when
  the stack shrinks below them (`backtrack`), is rewritten
  (`setDomainChangeStack`, `backtrackToGlobal`), or the domain is assigned.
- **Open-pair candidate scan.**  The probe worker keeps the pairs, in index
  order, that its last scan did not rule out by a tightness rule, and
  `HighsDomain::watchStack` marks that scan's stack size (void once the
  stack shrinks below it or is rewritten).  While the watch holds, the
  domain is the scanned one plus tightening stack entries, so the skipped
  pairs are ruled out again: the scan visits the kept list only, with the
  same candidates, order, work units (one per pair) and `prefiltered`
  count.

Verification: a shadow build rescanned every anchored row in full and
compared counts, deductions and threshold bit for bit (11 instances, seed
0: 860k anchored scans on sp98ic, 10.8k re-anchors, 0 mismatches; with the
length threshold lowered to 8 to drive the path through short rows with
deductions: 19 instances, 3.7M anchored scans, 73k deductions, 0
mismatches); a second shadow re-ran the full pair loop after every
candidate scan (18 instances, 1.7G skipped pairs, 0 candidate-list or
count mismatches).  Base vs final: lp-lp runs with probe fingerprints 55/55
identical (11 instances x seeds 0-4), `-r mip-lp` and plain HiGHS check
models 30/30, plain HiGHS on six HPR models 6/6.

Same-conditions census (seed 0, base -> new): sp98ic B&B 212.8 -> 173.8 s,
probe 42.4 -> 12.2 s, row scans 31.4 -> 4.1 s, candidate scan 7.1 -> 2.8 s;
sp97ar candidate scan 10.2 -> 7.1 s (the scan now visits 7.9 % / 13.6 % of
the pairs; the rest of its time is those pairs' loads); the other five
instances unchanged within 0.1 s.  Panel on same-L3 CPU pairs, every
(instance, seed) in both launch orders, seeds 0-4, 35/35 trees identical:
B&B **sp98ic 0.780** (0.750-0.843), **sp97ar 0.974**, OR10x500-0.50_10,
h80x6320d, mod010-0.5, nw04-0.1, neos-686190 0.998-1.003; a same-binary
control pair gave 1.001.  (A four-arm panel rotated over seven CPUs carried
a 2-4 % arm-position effect the per-CPU fit does not remove; pooled two
runs per code it gave sp98ic 0.773, all 11 instances 0.980, 55/55
identical.)  Not built: see
[measured negatives](measured_negatives.md).

### The acceptance window in the range pre-test (2026-10-31, bitwise, measured neutral, not merged)

**Verdict.** The change below (commit `63b1906cc` on branch
`feat/pin-node-lp-r74`) is bitwise and knob-free, but wall-neutral: B&B
1.000 on sp98ic over 20 seeds and 1.005 on sp97ar, within the control's
noise. Under the programme's rule that a lever is kept only when it adds
value it is not merged; the census and the panel are kept here because
they bound what any arithmetic-only scan lever can buy on these models
(the scans are load-bound per visited entry, so only visiting fewer
entries pays).

After the probe row-scan round the probe was about 7 % of sp98ic's B&B and
6-7 % of sp97ar's.  The probe scan-arithmetic round measured what is left of
it with the row-scan round's sampler (phase tags, inline
chains; `-g` build of the release code, seed 0, no
`BEERS_LAMBDA_PROBE_STATS`, node caps 80k / 60k) and per-entry outcome
counters in the row scans (`mkcnt74.py`):

| seconds (share of B&B) | sp98ic (B&B 121.7 s) | sp97ar (B&B 145.5 s) |
|---|---|---|
| row scans (`propagateRow*`, pre-tests, `adjustedUb/Lb`) | 3.34 (2.7 %) | 2.35 (1.6 %) |
| of which HighsCDouble arithmetic | 1.15 | 0.48 |
| anchored long-row lookup + re-anchors (row-scan round) | 1.06 (0.9 %) | - |
| candidate scan (open pairs, `complementarityPairValue`) | 1.88 (1.5 %) | 2.82 (1.9 %) |
| complementarity propagation incl. its heap | 0.71 (0.6 %) | 1.09 (0.7 %) |
| apply / undo entry loops | 0.70 (0.6 %) | 1.10 (0.8 %) |
| tier-1 test | 0.12 (0.1 %) | 0.34 (0.2 %) |
| queue predicate `markPropagate` (the call-bookkeeping round's open item) | 0.08 (0.1 %) | 0.14 (0.1 %) |

None of the models' scanned columns is integral.  Of the entries the
range pre-test passed to the HighsCDouble evaluation in probe passes,
**93 % (sp98ic, 70.2M of 75.5M) and 78 % (sp97ar, 19.7M of 25.2M) were
then rejected by `adjustedUb` / `adjustedLb`'s 1000-feastol window** (the
candidate does not move the bound by more than 1000 feastol), another
0.5M / 1.3M by the relative-improvement rule; the rest were accepted.  On
OR10x500-0.50_10 and h80x6320d nearly every evaluated entry is a
deduction (108.5M of 108.5M, 26.6M of 27.1M).  The pre-test only proved
rejections for moves that reach the opposite bound (and, with the 2026-10-24
relative clause, moves above 70 % of the range, which needs the move to
exceed `epsilon` first): an entry inside the window whose column's range
is below about 3.3 windows (where 70 % of the range is not reached) or
whose move is within `epsilon` (the candidate snaps to the opposite
bound) was always evaluated.

**Change.**  `propRowEntryCannotTighten` also proves the window rejection
for continuous columns with finite range: a margin-reduced slack of at
least `|a_j| (range - 1000 feastol)` puts the candidate within the window
of the bound it would tighten (`c + 1000 feastol >= ub` in exact
arithmetic, so in double too, since `ub` is a double; symmetric for lower
bounds).  When the move may be within `epsilon` (the candidate may snap
to the opposite bound), it also requires that the snapped value fails the
same double test (`!(lb + 1000 feastol < ub)` and
`!(ub - 1000 feastol > lb)`, the expressions of `adjustedUb` /
`adjustedLb`).  The margin is the one-infinity skip's (`1e-12` times the
magnitudes); `a_j
1000 feastol` adds one rounding far below it.  Skipped entries are ones
the full computation rejects, so the deductions, their order and every
work counter are unchanged.  Integral columns keep the range test.

**Verification.**  `BEERS_PROP_ROW_SKIP_SHADOW=1` (21 instances, seed 0):
0 mismatches; would-skip sp98ic 53.4M -> 71.4M of 73.1M tests, sp97ar
31.8M -> 39.0M of 40.3M, the other 19 instances +0-0.28M.  Base vs W:
lp-lp with probe fingerprints 75/75 identical (15 instances x seeds 0-4),
`-r mip-lp` 14/14, plain HiGHS check models 16/16, plain HiGHS on six HPR
models 6/6.  Same-conditions census (seed 0, both on one CCD): sp98ic row
scans 3.34 -> 2.07 s (HighsCDouble, `adjustedUb/Lb` and contributions
1.42 -> 0.32 s, pre-tests 0.27 -> 0.50 s), i.e. 1.0 % of B&B; sp97ar 2.35
-> 1.92 s (0.3 %).  Panel on same-L3 CPU pairs, every
(instance, seed) in both launch orders, 60/60 trees identical: B&B
**sp98ic 1.000 over seeds 0-19** (per seed 0.974-1.039), **sp97ar 1.005**
(seeds 0-9), OR10x500-0.50_10 0.990, OR5x250-0.25_2 1.003,
interKP-500-100-2-2 0.995, mod010-0.5 1.004, h80x6320d 1.000, neos-686190
0.999 (seeds 0-4); a same-binary control pair gave 0.999 (sp98ic per seed
1.020 / 0.983).  The 1.27 s of scan samples the census no longer sees do
not show up in B&B: the scans wait on the column-bound loads of the
entries they visit, and the arithmetic that went ran in their shadow.
What is left of the scans is load latency per visited entry; a further
scan lever has to visit fewer entries, not compute less per entry.
Not built: see [measured negatives](measured_negatives.md).

## Evidence

All on a Mac (arm64, 8 cores) on 2026-10-15/16, `-t 300 -j 1 -r lp-lp
--highs-option mip_max_nodes=300` unless noted, one solver process at a time.
The machine was shared with other jobs (load average 14-150 during the
runs), so the timings below are local diagnostics, not a benchmark claim.

**Identity.** Arms (2026-10-15/16, when the gates were switches): all gates
on (default), all three off, row-skip shadow, fused-capacity shadow. Compared: status, primal and dual bound, nodes, LP
iterations, synthetic ticks and every `BEERS_LAMBDA_PROBE_STATS` counter
including the order-sensitive probe fingerprint.

| instance | outcome (on) | probe candidates / pins | row-skip shadow: tests / would-skip / mismatches | fused shadow: checks / mismatches | arms |
|---|---|---|---|---|---|
| xuLarge1000-1 | Optimal, 72 nodes, 3794 LP it. | 561 / 4 | 14.66M / 14.40M / 0 | 112036 / 0 | identical |
| xuLarge600-1 | Optimal, 15 nodes | 50 / 0 | 1.02M / 0.90M / 0 | 6367 / 0 | identical |
| OR30x250-0.25_6.dat-50 | node limit, 9147 LP it. | 21305 / 0 | 14.95M / 14.14M / 0 | 1.30M / 0 | identical |
| interKP-300-100-2-1 | node limit, 36419 LP it. | 32195 / 12844 | 2.21M / 1.37M / 0 | 386958 / 0 | identical |
| general20-20-10-20-20-4 | node limit | 1990 / 28 | 295292 / 276852 / 0 | 25636 / 0 | identical |
| bmilplib_410_8 | Optimal, 5 nodes | 14 / 0 | 209732 / 136142 / 0 | 1150 / 0 | identical |
| rndgraph-25_1-3-3_002 | Optimal, 5 nodes | (no candidates) | 19494 / 13447 / 0 | 1649 / 0 | identical |
| interdiction55-10 | Optimal, root | (no tree) | -- | 55 / 0 | identical |
| enigma-0.500000 | node limit | 1310 / 0 | 14447 / 11073 / 0 | 430 / 0 | identical |
| T1-6-2 (`-r mip-lp`) | Optimal, 112 nodes | 104 / 0 | 27341 / 22969 / 0 | 1369 / 0 | identical |
| drayage-25-23_0_100 | node limit | 418451 / 0 | 113193 / 0 / 0 | 84649 / 0 | identical except total LP iterations |

drayage's total LP iterations differ between every pair of runs, including
three runs of the all-off arm (114050, 115243, 114551): its heuristics run on
wall budgets. Bounds, nodes, synthetic ticks and all probe counters,
fingerprint included, are equal in all of its runs. xuLarge1000-1 likewise
drifts under heavy load (its root heuristics and complementarity probe have
deadlines; one all-off run at load ~80 ended with 76 nodes, two reruns with
72), so identity comparisons on it need matched load or a same-arm control.
The plain MIP `bell5` (`highs` binary) is identical in all arms (316 nodes,
1936 LP iterations). The registered test `beers_lambda_probe_propagation_identity`
repeats the comparison on general20-20-10-20-20-4, bmilplib_110_10, T1-6-2
(`mip-lp`) and bell5; since the switches were retired (2026-11-14) its arms
are the default and the two shadows, which must find no mismatch. It failed
when the pre-test was weakened to half the range or the fused threshold was
perturbed by one part in 10^15 (both checked once by hand, 2026-10).

`-j 4` full solves (no node cap) agree on status and bounds: xuLarge1000-1
Optimal, 72 nodes in both arms; interKP-300-100-2-1 Optimal 1585.58553719 in
both; OR30x250 reaches the 300 s limit in both with the same incumbent and
dual bounds 34666.8 (on) / 34668.6 (off), node counts load-dominated.

**Timing.** Five alternating pairs per instance (order flipped each round),
wall time inside `lambdaProbeNode` (`BEERS_LAMBDA_PROBE_STATS`) and the
reported branch-and-bound time; median [range]. Every run of an instance had
the same outcome and probe counters.

| instance | probe off | probe on | ratio | tree off | tree on | ratio |
|---|---|---|---|---|---|---|
| xuLarge1000-1 | 0.338 [0.318-0.348] s | 0.225 [0.201-0.228] s | 0.67 | 2.48 [2.46-2.54] s | 2.38 [2.34-2.46] s | 0.96 |
| OR30x250-0.25_6.dat-50 | 0.326 [0.304-0.335] s | 0.228 [0.227-0.232] s | 0.70 | 1.04 [1.00-1.07] s | 0.94 [0.92-1.01] s | 0.90 |
| interKP-300-100-2-1 | 0.048 [0.048-0.054] s | 0.042 [0.041-0.046] s | 0.87 | 0.75 [0.74-0.81] s | 0.73 [0.72-0.75] s | 0.97 |

The tree saving includes node propagation outside the probe, which uses the
same row scan. Earlier single-gate pairs (row skip alone, three pairs) gave
probe ratios of about 0.75 on both xuLarge1000-1 and OR30x250.

What is left: applying deductions and backtracking them (the forward and
reverse activity updates, about 40 % of the remaining OR30 probe and most of
interKP's) and the pre-test itself. The pre-test leaves little to a stronger
test: on OR30x250 only 0.2M of 14.95M examined entries were neither skipped
nor accepted, so a test that also used `adjustedUb/Lb`'s 30 % relative
improvement rule could skip at most 1.4 % more entries.

## Propagation lever evidence (2026-10-25)

Moved to [measured negatives](measured_negatives.md#lambda-probe-propagation-behaviour-levers-2026-10-25)
with the removal of the λ-probe propagation lever round's knobs in the first
pruning pass.

