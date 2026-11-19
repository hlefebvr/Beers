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
move a gate decision, a pin and the whole tree. The three changes recorded
here remove only work whose result is known in advance; deductions, domain
stack contents, capacity thresholds, queues and every work counter stay bit
for bit those of the original code. None of them has an off switch (the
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
