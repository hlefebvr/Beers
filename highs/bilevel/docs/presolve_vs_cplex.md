# Presolve: measured standing against CPLEX, and what is worth doing next

**Scope.** Why our presolve costs what it costs on the KKT reformulation, where CPLEX
genuinely reduces further, and which of the obvious levers have been measured and
rejected. Everything here is a measurement or a control experiment; nothing is a
plan. Companion docs: `presolve_paper_analysis.md` (the technique catalogue),
`presolve_raw_index_contract.md` (the index/remap rules any new reduction must obey).

Baseline for the numbers: curated 434-instance set, `-t 300`, solver `-j 1`,
comparing hb against `sos1kkt-v2-300` (CPLEX). All timings are medians of paired,
back-to-back runs — the box runs concurrent solves and absolute wall times swing
±40%, so unpaired timings from this machine mean nothing.

---

## 1. The two fronts, and their current status

**Front A — presolve time.** 11 instances where our presolve was 3x+ slower and
at least a second behind. On nearly all of them we end with *fewer* rows than
CPLEX: we reduce more and pay for it. This was a cost/benefit and efficiency
question, never a capability gap.

Root cause was **not** the complementarity fixpoint loop (it does not spin: 4–13
iterations) and not the C5 redundancy rescan (≤8% anywhere). It was
`complementarityProbing` re-scanning the entire pair vector, in three separate
places, on every propagation sweep of every probe. See §2.

**Front B — reduction strength.** Closed. The 23x/37x row gaps on `neos-873061`
were measured before the C5 rule was default-ON; with C5 the gap is 1.13x and
1.02x, and on `_0_100` we have fewer columns and nonzeros than CPLEX. The
residual on that instance is the **LP engine**, not presolve: on the *reduced*
model, HiGHS dual simplex takes 12.3s / 48,876 iterations where HiGHS IPM takes
1.48s. That is the evidence base for a barrier root-LP lane — it is the residual
*after* the structural work, not a substitute for it.

## 2. The rescan bug class (the whole of Front A)

Three instances of one shape, found in two rounds. Each re-derived, from
scratch, a quantity that changes incrementally:

| what re-scanned | cost where it hurt |
|---|---|
| pair vector, per propagation sweep, per probe | supportcase19_0_100: ~17e9 evaluations = 36.9s = 85% of presolve |
| `staticPairs` re-pushed into every sweep of every probe | nexp-150: 149.6M pair-rule calls, nearly all on pairs already resolved earlier in the same pass |
| `rebuildStaticPairs` re-scanned all pairs after every commit | neos-787933: 16,058 commits × 232,848 pairs = 3.74e9 evaluations = 6.02s, while `|staticPairs|` was 0 throughout |

Fixed with a column→pairs adjacency plus a min-heap that replays the original
ascending single pass exactly, then incremental dirty-column maintenance of the
static set. Both supportcase19 splits are now at CPLEX parity (7.9 vs 7.8, 6.5
vs 6.3); probing is 41–142x faster on the affected instances.

**The correctness argument that makes the incremental version safe** is worth
restating, because it is the reusable part: the filtered set is a strict *subset*
of the eager set (`staticQualifies` implies the base predicate), and every
predicate involved is monotone in the tightening direction. So an incomplete
dirty list can only cause a *looser* committed bound — a lost reduction, never a
wrong commit. Failure is one-directional by construction. This was verified, not
just argued: an instrumented build recomputed the full set at every refresh and
found zero divergence over ~2.5e10 pair-checks.

**Lesson.** When one rescan of this shape turns up, grep the whole family before
declaring it fixed. Round 1 fixed one and missed two.

## 3. Why we are 5.9x slower than CPLEX on the square4x family

This one resisted the easy answer. "The model is large and dense" explains our
cost; it does not explain their speed.

Like-for-like (CPLEX never logs its input nonzero count; it was reconstructed
from row/column deltas and cross-checked on the output side, where its 22,490
extra surviving nonzeros match its 22,513 surviving complementarities to within
the slack-definition count):

|  | hb | CPLEX (1 thread) |
|---|---|---|
| rows / cols / nnz in | 109,106 / 251,608 / 35.78M | 192,846 / 396,939 / ~36.01M |
| rows / cols / nnz out | 13,541 / 59,373 / 9.46M | 24,765 / 70,639 / 9.48M |
| complementarities in → out | 95,029 → 22,513 | 95,029 → 22,513 |
| presolve wall | 22.62 s | 3.87 s |
| µs per input nonzero | 0.632 | 0.107 |

CPLEX processes **1.77x our rows at the same nonzero count** and reaches a
*larger* model. So:

- **work attempted: 1.0x** — we do not attempt more.
- **reductions achieved: 1.0x** — same surviving pairs, same removed count.
- **raw throughput: the entire 5.9x.**

That splits into two sub-terms:

**1.7x — families that yield nothing.** 100% of our reductions come from one
initial row+col scan. The remaining 9.23 s (41% of presolve) — fast loop,
parallel rows/cols, aggregator, sparsify, complementarity probing and
tightening, shrink, scaleMIP — removes 0 rows, 0 columns, 0 nonzeros. Same
picture on square41. Each family already runs exactly once, so there is no work
budget to tune; skipping them requires a *predictive* gate, which would change
which reductions fire on every other instance. Not attempted for that reason.

**3.4x — the productive scan itself.** Per input nonzero we execute 1.26 `link`,
0.74 `unlink`, 3.0 row-vector traversals, 0.39 `findNonzero`. By profile share:
~37% is the splay-tree-per-row / linked-list-per-column dynamic matrix (CPLEX
bulk-compacts CSR/CSC; we pay O(log len) per nonzero removed), and ~39% is
`HighsCDouble` double-double arithmetic in the implied-bound and activity
bookkeeping. `setInput` alone is 91 ns per nonzero — more than CPLEX spends per
nonzero on its entire presolve.

**Conclusion: the remaining constant is HiGHS core data structures**, not
anything bilevel-specific and not a defect. Two further candidates were
identified and deliberately *not* implemented, both because they would alter
reduction order: reusing `storeRow`'s positions inside
`updateColImpliedBounds` (~5%), and gating the zero-yield families (41% here).

**One avoidable slice was found and fixed.** `equations` is a `std::set` keyed by
(row size, row index); re-keying was eager, one red-black erase+insert per
removed nonzero — 18.8M re-keys of ~2,300 distinct rows on square47_0_100.
Deferred behind a read-scope that flushes before each of the three functions
that read the set, so no reader can observe a deferred state and walk order is
unchanged. Re-keys drop to 2,226; presolve −11% to −33% on the family.

**A phantom, for the record.** CPLEX's apparent 28x advantage on
`square47_50_50` was CPLEX *aborting*: `Inconsistency between regular and SOS
constraints`, no reduced model, 0 nodes, status Infeasible. Its 0.77 s is
time-to-abort. We return the same verdict — just after the full scan, because our
infeasibility surfaces inside `complementarityBoundTighten` in the fast loop
while CPLEX checks SOS consistency up front. That is a small early-exit
opportunity, not a throughput gap.

## 4. Measured dead ends

Recorded so they are not re-proposed. Each was implemented or instrumented far
enough to produce a number.

**Depth-2/3 complementarity enumeration — dead.** On `interKP-100-100-1-4`,
doubles refuted 185 of 780; but C(40,2) − C(35,2) = 185 exactly, i.e. every
refuted pair merely *contains* an already-refuted single. Zero irreducible
2-conflicts, zero irreducible triples. The subsumption arithmetic is exact, so
this is structural rather than instance-specific. Instrument gap worth knowing:
the depth-2 diagnostic is column-pair-only, so row-pair-only models
(`sorrell3`, `neos-873061`) produced no output at all.

**A second full presolve pass — measured, does not pay.** Motivation was sound:
`dropResolvedComplementarityPairs` physically erases released pairs, so once the
vector empties `hasComplementarity()` flips false mid-run and the entire banned
dual family (dual fixing, dominated/forcing columns, free and implied-free
substitution, dependent-equation removal) unlocks — but only for rows and
columns subsequently marked changed. Re-running the full scan after the fixpoint
should therefore recover reductions the ban hid. Implemented behind
`HBS_SECOND_PASS` (default off; at most `HBS_SECOND_PASS_MAX` re-entries, and
beyond the first a >0.1% reduction is required to continue).

It fires on **1 of 92** instances in a uniform random curated sample, and 4 of 15
hand-picked pair-heavy ones. Best case `vpphard_50_50`: 29,618 → 29,499 rows
(−2.0% nonzeros) for +28% presolve time; the root LP does not move. On `cod105`
and `sorrell3` it fires and removes nothing.

The ceiling is *provable*, which is why this is closed rather than parked: the
vpphard result lands on exactly the number our presolve reaches when the same
model is dumped as plain MPS with no annotations and every dual reduction live
from pass 1. The second pass reaches the unbanned fixpoint and not one row
further. CPLEX's 2,321 rows are therefore not a scheduling difference.

**The transferable result from that control, and the reason it matters more than
the feature:** on our KKT models the *generic dual-reduction family is worth
~0.4% of rows*, while the bilevel-specific complementarity reductions are worth
60–70%. On `cod105` the plain-MPS control is three times **worse** than the
annotated path (2,797 vs 932 rows) — `complementarityBoundTighten` and C5 do
essentially all the work there, and CPLEX's 7 rows must come from a different
KKT formulation rather than from better scheduling of generic rules.

**Consequence for planning: further presolve effort belongs in the
complementarity-specific rules, not in re-scheduling or strengthening the
generic ones.**

## 5. Open

- **Barrier / IPM lane for the root LP.** Best-evidenced remaining item; see §1.
- **Reformulation density.** On square4x the cost is one sweep over a 9.46M-nonzero
  KKT model. The `-R` block is *not* the cause (it is skipped on that instance;
  `-X` yields a byte-identical LP). Any win must come from the reformulation
  itself, or from a decision not to presolve this class at full strength.
- **`-X` hidden presolve cost.** On square47, `-X` costs +13.2 s in two extra
  `HPresolve::presolve` calls charged to preparation and invisible in the
  `Presolve` line, for a byte-identical LP.
