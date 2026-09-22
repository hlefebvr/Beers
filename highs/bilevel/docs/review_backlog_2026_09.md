# Review backlog (2026-09)

Remainder of the ten-domain review of the fork against upstream HiGHS
`04024d701`. Everything already fixed is on branch `cleanup` (20 commits);
this file is what is **left**.

Status key: `OPEN` · `FIXED` (landed, with the verification) · `PARKED`
(deliberate, with reason) · `MOOT` (the code it concerned no longer exists) ·
`REFUTED` (the premise was measured false) · `REVERTED` (fixed, then backed
out — the entry says why, and those entries are the most useful ones here).

Severity is the reviewer's, re-checked against the current tree where noted.
"Verified <date>" means the code was re-read on `cleanup` and the finding still
stands; unmarked items are as-reported and may have moved.

---

## 1. Soundness — can return a wrong answer

> **Every measurement in this section states the relaxation mode it was taken
> in.** This is not bookkeeping: `-r lp-lp` (the default) relaxes ALL primal
> columns, while `-r mip-lp` relaxes only from `ul_num_primal_vars` on, so the
> LEADER keeps its integrality while complementarity pairs are live
> (`relax_all_vars`, `kkt_reformulation.hpp`). A whole class of presolve
> reduction is unreachable in the first mode and routine in the second. The
> first pass over this section measured only `lp-lp` and consequently refuted
> two entries that are real — see 1.3 and 1.5.

### 1.1 FIXED 2026-09 · CRITICAL · z-cancellation tolerance scaled with the row
`highs/mip/HighsSdRootAggregate.cpp`, `sdAggregateBlock`

```cpp
if (std::abs(agg[c]) > 1e-7 * std::max(1.0, scale)) { ... reject ... }   // was
if (std::abs(agg[c]) > 1e-9)                        { ... reject ... }   // now
```

`scale` was the aggregated row's own magnitude, so residual z coefficients
scaled with the row. The z columns are FREE and zero-cost: there is no box to
charge a residual to, so **any** nonzero residual makes the projected row
invalid, which the code's own comment states. The test is now absolute.

MEASURED before and after, on the 159 of 434 curated instances whose run
actually reaches this test (a temporary `[ZRES]` instrument printing the
z-residual, the row scale and both verdicts):

| quantity | value |
|---|---|
| instances reaching the test | 159 (all major families; 45 `general*`) |
| largest z-residual ever observed | 1.068e-13 |
| largest z-residual on `general*` | 0.000e+00 (exact cancellation) |
| largest value of the OLD threshold | 1.939e-02 |
| rows the old test accepted and the new one rejects | **0** |

So the loose test was never actually admitting a bad row on this benchmark
set — the fix removes seven orders of magnitude of unearned headroom on a
soundness guard, at zero measured behaviour cost. ctest 207/207 and all
reference node counts unchanged.

### 1.2 VANISHED 2026-09 · MEDIUM-HIGH · the S1 bug class at a second site
was `highs/bilevel/core/kkt_reformulation.hpp:2186`, inside
`add_root_sd_cuts_kelley`

`if (std::abs(v) <= 1e-11) continue;` dropped a coefficient from a Kelley SD
row without compensating `row_lower`, on a row added to the master model as a
hard constraint. No fix was written: `add_root_sd_cuts_kelley` was deleted
whole with the lazy SD path, so the site no longer exists. No surviving path
has the same pattern — every remaining permanent-row builder goes through
`highsSafeDropTinyCoefficientsOverBox`.

### 1.3 FIXED 2026-09-09 · HIGH · `finaliseProbing` misses the complementarity guards
`highs/presolve/HPresolve.cpp`, `finaliseProbing`

`removeRow(delrow)` over `cliquetable.getDeletedRows()` and the clique-lifting
`addToMatrix` had no `isComplRow` guard, unlike every other row-touching path
in the file (`checkRowRedundant`, `forcingRow`, `strengthenInequalities`,
`liftingForProbing`, `storeLiftingOpportunity`).

> **This entry was REFUTED on 2026-09-09 and the refutation was WRONG.** It
> rested on "integrality and complementarity are mutually exclusive in this
> pipeline", measured as 974 `finaliseProbing` calls over 10 instances with
> `hasComplementarity()` false in every one. Both numbers are correct **and
> both were taken in `-r lp-lp` only**, the one mode in which
> `relax_all_vars` starts at column 0 and strips the integrality that
> `finaliseProbing` needs to run at all. The gate was measured shut by
> measuring only the configuration that shuts it.

Re-measured on the same 434 curated instances with **`-r mip-lp`**:

| quantity | value |
|---|---|
| instances with integer cols AND live pairs simultaneously | **348** |
| `finaliseProbing` runs with pairs live | **1523**, over 325 instances |
| instances where the unguarded `removeRow` deletes a COMPL row | 4 |
| instances where clique lifting targets a COMPL row | 3 |
| instances where probing tightens a COMPL MEMBER column | 30 |

Fixed by guarding both sites:

- the removal takes the same guard, and the same reasoning, as
  `checkRowRedundant`: delete only when `rowComplDual[row] >= 0 &&
  col_upper_[rowComplDual[row]] <= primal_feastol`. "Redundant as a clique
  inequality" says nothing about the pair, because the row also carries the
  slack the complementarity is stated over.
- the lifting is skipped outright for complementarity rows. There is no
  pinned-dual escape here: lifting rewrites the row's slack function (and
  shifts both sides on the `val == 0` branch), so the pair's reference
  residual moves even when the dual is fixed at zero.

MEASURED effect, `-r mip-lp`, on the four instances that exercised it —
the count is of the `"model may be relaxed"` release diagnostic, i.e. a direct
count of how many times the model was actually relaxed:

| instance | unguarded | guarded |
|---|---|---|
| `gmu-35-50_0_100` | 8 | **0** |
| `neos-4722843-widden_0_100` | 19 | **0** |
| `ns1830653_0_100` | 2 | **0** |
| `ns1830653_50_50` | 2 | **0** |

31 relaxations removed, none introduced. `-r lp-lp` is bit-for-bit unchanged
(ctest 207/207 and all eight reference instances identical), which is expected:
the guard can only fire where pairs are live during probing, which never
happens there. No wrong final answer was demonstrated — the affected instances
hit the time limit — but `neos-4722843-widden_0_100` goes from NO incumbent
at all to 39723.6136575 with the guard.

### 1.4 REFUTED 2026-09-09 · was HIGH · flags/pairs desync in `shrinkProblem`
> Refutation CONFIRMED on review, independently re-derived. Caveat: the flip
> metric behind it was measured in `-r lp-lp` only. The structural argument
> (flags and pairs are compressed by the same maps, so `isComplMember` can
> never be falsely FALSE; the only divergence is stale-TRUE, and both
> `rowComplDual` readers take the safe branch on `-1`) is mode-independent,
> which is why this one survives where 1.3 did not.
>
> Data review added: `hasComplementarity()` DOES flip TRUE->FALSE mid-presolve
> on `neos-873061_0_100` (1 of 63 sampled, 93136 original row pairs), so the
> dual-reduction unlock is reachable. Harmless there because the presolved
> model ends with 0 pairs, so `remapComplementarityPairs` restores none.
`highs/presolve/HPresolve.cpp:1378-1381, 1433-1436, 1455`

Two claims, and both fail -- the first on argument, the second on measurement.

**The desync cannot point the dangerous way.** Member flags are compressed with
the *same* `newColIndex`/`newRowIndex` maps that decide which pairs survive, so
a column in a surviving pair always keeps its flag: `isComplMember` can never
be falsely FALSE. The only achievable divergence is a *stale-true* flag left
behind by a pair that was dropped, i.e. the flag set is a **superset** of the
true member set. Every consumer treats that conservatively -- it declines a
reduction it could have made. The same holds for `rowComplDual[i] = -1` beside
a still-set `rowComplMember[i]`: the two readers, `checkRowRedundant`
(`:4259`, refuses to remove the row) and `removeRow` (`:9970`, records
verdict 2 = unresolved), both take the safe branch on `-1`.

The one shape that *would* be unsound is `hasComplementarity()` going false
(lifting the blanket dual-reduction ban) while `remapComplementarityPairs`
later rebuilds pairs from the immutable original model. That is a real
composition and worth having checked.

MEASURED over the 434 curated instances at `-t 20`, with a `[CDS]` instrument
that recomputes the flags from the surviving pairs after every shrink and
compares, plus a `[CDS] RESTORE` probe around `remapComplementarityPairs`:

| quantity | value |
|---|---|
| instances where `shrinkProblem` runs | 386 |
| shrinks with complementarity pairs live | **377** |
| stale-true col flags / row flags / `rowComplDual` | **0 / 0 / 0** |
| missing (falsely-false) col / row flags | **0 / 0** |
| in-presolve pairs emptied then restored by the remap | **0** |

The instrument's own reachability is established by the same output: it prints
`shrink#1: hasCompl=1 pairs=25 rowpairs=44` on 2AP05-13, so it is observing
live shrinks with pairs present, not a path that never runs.

### 1.5 PARKED 2026-09-09 (re-argued on review) · MEDIUM · verdict-2 release
`highs/presolve/HPresolve.cpp`, `dropResolvedComplementarityPairs`

`if (dual_pinned || residual_zero || removed)` releases a row pair even when
the recorded verdict is 2 ("row still slack, dual not pinned"), i.e. it
RELAXES the model, and said so only at `kWarning`.

Changed: the diagnostic is raised to `kError`. Control flow is deliberately
unchanged — the model is relaxed, not infeasible, so `kPrimalInfeasible`
would be the wrong verdict, and the release is what keeps the pair vectors
consistent.

> **The original justification for parking was FALSE and is retracted.** It
> read: "MEASURED over the 434 curated instances this branch never fires
> (841291 row-pair releases, 330 of them by row removal, verdict 2 exactly 0
> times), so changing control flow here would be a change to a path no
> measurement can exercise." Those numbers are reproducible **but were taken
> in `-r lp-lp` only**. In `-r mip-lp`: **893617 releases, 31 of them verdict
> 2**, on `gmu-35-50_0_100`, `neos-4722843-widden_0_100`, `ns1830653_0_100`
> and `ns1830653_50_50` — the same four instances as 1.3, which is not a
> coincidence: 1.3's unguarded `removeRow` is what produced them.
>
> With 1.3's guard in place all 31 disappear. So the path is now unexercised
> for a REASON, rather than unexercised by luck of the measurement mode. That
> is the actual argument for parking, and it is contingent: if a future
> reduction deletes a complementarity row with a live dual by some other
> route, this branch fires again and silently relaxes the model.
>
> Also corrected: `removed` is 331, not 330.

Two further review corrections, neither changing the decision:

- `highsLogUser` gates `kWarning` and `kError` IDENTICALLY (`highs/io/HighsIO.cpp`);
  only the prefix differs, and `output_flag` suppresses both. So "kWarning is
  routinely filtered in batch runs" is not true inside HiGHS. The `kError`
  prefix is still worth having — it is what makes the line greppable and makes
  it read as a defect rather than a note — but not for the stated reason.
- `HPresolve.cpp` emits the SAME "model may be relaxed" verdict for column and
  row pairs deleted without resolution at two other sites, both still
  `kWarning`. So "this is the one release reason that actually relaxes the
  model" is wrong; it is one of three. ~~The other two are candidates for the
  same treatment and are NOT addressed here.~~ **DONE 2026-09-21:** both
  `shrinkProblem` release sites (column-pair and row-pair) raised to `kError`,
  with the comment citing the greppable-prefix reason rather than the
  retracted "filtered in batch runs" one.

### 1.6 REFUTED 2026-09-09 · was MEDIUM · integral shift on complementarity members
> Conclusion CONFIRMED on review, **stated reason RETRACTED.** The entry
> argued the KKT model has no integer columns; that is an `-r lp-lp` artifact
> (see the banner above). In `-r mip-lp` integral shifts go from 1 to **455**.
> Still **0** land on a complementarity member, in EITHER mode, so the
> conclusion holds — but the real reason is that integer columns are LEADER
> columns while pair members are follower/dual columns. That is an empirical
> separation, not a structural guarantee: `detectImpliedIntegers()` runs and
> can mark follower columns `kImplicitInteger`, so this could break without
> anyone touching the shift code.
`highs/presolve/HPresolve.cpp:5301-5317, 4667`

Same structural reason as 1.3. The shift is gated on
`integrality_[col] != kContinuous`, and the KKT model has no integer columns
except in `[sd-exact]` mode, which has no pairs. MEASURED over the 434 curated
instances at `-t 20` (`[P16]` instrument on every `transformColumn` shift):

| quantity | value |
|---|---|
| integral shifts across the whole set | **1** (rndgraph-25_3-3-3_001, an sd-exact model) |
| shifts landing on a complementarity member | **0** |
| `hasComplementarity()` at that shift | false |

`colBoundPairPrimal` really does defend against scaling and not shifting, so
the code reading stands; there is simply no reachable pair to shift. Nothing
implemented.

### 1.7 CLOSED 2026-09-21 (margin measured: REJECTED) · MEDIUM · unmargined scratch-FBBT floor
> Park CONFIRMED in kind on review (re-measured over 63 instances:
> `col-slack-zero` 33 scratch-only commits with decisive `r_ub` exactly 0.0,
> `col-slack-pos` 92 commits with worst margin 0.046 = 46000x eps,
> `col-dual-*` 0). **Caveat the entry should carry:** "distance to threshold"
> measures how ROBUSTLY the test passes, not whether the unmargined scratch
> bound is itself valid — which is the risk this entry actually names. The
> park is defensible on strength grounds; the evidence is adjacent to, not
> on, the soundness question.
`highs/presolve/HPresolve.cpp:6893-6896 → 7099, 7108, 7118`

The floor is real, is ON by default, and does drive permanent commits -- the
entry is right about all three, and the code comment at
`complFreshImpliedBounds` already declares it an open gap rather than an
oversight. What was missing was whether any decision is actually *close*.

MEASURED over the 434 curated instances at `-t 20` (`[P17]` instrument firing
on every commit whose scratch-free certificate `lbHard/ubHard/rHard_*` would
NOT have fired, recording the decisive value and its distance to the
threshold):

| rule | scratch-only commits | decisive value | distance to threshold |
|---|---|---|---|
| `col-slack-zero` | 262 403 | `r_ub` = **exactly 0.0** in all 262 403 | 1.0e-6 = eps |
| `col-slack-pos` | 366 | `r_lb` >= **1.16e-3** | >= 1158 x eps |
| `col-dual-pos` | 17 | `lb_l` >= **1.0** | >= 1e6 x eps |
| `col-dual-zero`, `row-dual-zero` | 0 | -- | -- |

262 786 permanent commits across 16 instances rest on the scratch floor, so the
exposure is large; but **no decision on this set is within a margin's width of
flipping**. The dominant rule's certificate is an exact zero, not a near-miss,
and the other two clear the threshold by three to six orders of magnitude.

Not fixed, deliberately. A `complCertMargin`-sized margin
(`feastol * max(1, 10*row_scale) / |val|`) would be inert on the 262 403
exact-zero cases but *could* flip the 366 `col-slack-pos` commits once the row
scale exceeds ~116 -- a behaviour change of unknown sign on a strength-critical
rule, which is exactly the shape of the two fixes this review round had to
revert. The follow-up experiment that would settle it: instrument the
would-be margin at those three sites, count the flips, and only then decide.

**EXPERIMENT RUN 2026-09-21 -- the prediction above was INVERTED, margin
REJECTED.** Temporary `[P17B]` instrument (env `HBS_P17B`, read-only): for
every scratch-only commit, re-evaluate the full rule chain on a variant whose
scratch floor is widened outward by the column's worst one-hop margin
`maxM = max over live incident rows of complCertMargin(row)/|val|`, and log
decisive value, margined value, and which rule the margined chain fires.
Full 434-instance sweep at `-t 20`, `-j 1`, jobs 3:

| rule | scratch-only commits | instances | flips |
|---|---|---|---|
| `col-slack-zero` | **262 403** | 13 | **262 403 = ALL** (262 388 to none, 15 to `col-slack-pos`) |
| `col-slack-pos` | 319 | 4 | 0 (decisive >= 2.20e-2, shave ~1e-5) |
| `col-dual-pos` | 17 | 2 | 0 (decisive >= 1.0) |

The inversion: every `col-slack-zero` decisive value is exactly `+/-0.0`, and
the SMALLEST possible margin in the family (`10 * primal_feastol / |val|` ~=
1e-5 at unit scale) is already 10x the rule's `eps = 1e-6` -- so the margin is
not "inert on the exact-zero cases", it fails ALL of them, categorically, at
any row scale. Meanwhile `col-slack-pos` never comes within three orders of
magnitude of flipping (the "row scale > ~116" arithmetic aimed at the wrong
rule). Margining the floor would not harden it; it would delete the dominant
rule outright on 13 instances. (The 15 `col-slack-pos` reroutes are crossed
scratch boxes where both certificates held and the else-if order picked
`col-slack-zero`; under the margin they would pin the dual instead of the
primal -- academic once the margin is rejected.)

Decision: the floor stays unmargined, now by measurement rather than by
"no near-miss". The soundness comfort is also sharper than before: across all
262 739 scratch-only commits the decisive value is either exactly `+/-0.0` or
`>= 2.2e-2` -- nothing anywhere near the threshold on either side, consistent
with exact propagation arithmetic, not accumulated drift sitting on eps.
(Counts vs the 2026-09-09 table: `col-slack-zero` 262 403 = identical,
`col-dual-pos` 17 = identical, `col-slack-pos` 366 -> 319 on the current tip.)
Instrument stripped after the sweep; this table is its record.

### 1.8 FIXED 2026-09-09 · MEDIUM · ll_presolve C1.d tolerance points the wrong way
> Change CONFIRMED correct on review, including the lb-side mirror
> (`a<0`, so `t_hi/a >= lb  <=>  t_hi <= a*lb`) and that no caller depends on
> the looser behaviour (`dom_*_row_` feeds only `apply_dominated`, which pins
> a dual ub to 0 — a restriction — and a heuristic-only shift list).
>
> **One framing correction:** "it can only refuse a certificate, never add
> one" is not true as stated. In BOUND space the new margin is
> `kForcedEps/|a|` (1e-9/|a|) against the old `kCertEps` (1e-6), so for
> `|a| < 1e-3` the new test is LOOSER, by up to 1000x. Measured: **0 added**
> across 434 instances in both modes — every decisive case has `a == 1`
> exactly — so this is unexercised, not impossible. The change is right for
> the reason the ROW-SPACE bullet in the code comment gives: the quantity the
> absorption certificate needs bounded is the witness row SLACK
> `t_hi - a*bound`, which the new form caps uniformly at 1e-9.
>
> Minor: on large-magnitude rows an absolute 1e-9 can fall below the rounding
> noise of `t_hi`'s own accumulation, degenerating to exact `<=` and losing
> valid reductions. Strength, not soundness.
`highs/bilevel/core/ll_presolve.hpp:1534, 1545`

Confirmed, and the only entry in this section that was reachable. The C1.d
dual-shift certificate needs the witness row TIGHT whenever the bound
multiplier is positive, and it is tight only because
`y_j <= t(x)/a <= t_hi/a <= ub_j` collapses to equality. The permissive
`t_hi/a <= ub + kCertEps` breaks that chain: the witness row may carry a slack
of up to `a * kCertEps`, complementarity then forces its lambda to 0, and the
multiplier `apply_dominated` pins to 0 has nothing to absorb it.

```cpp
if (t_hi / a <= ub + kCertEps)     { ... }   // was  (permissive, 1e-6)
if (t_hi / a >= lb - kCertEps)     { ... }   // was
if (t_hi <= a * ub + kForcedEps)   { ... }   // now  (dust only, 1e-9)
if (t_hi <= a * lb + kForcedEps)   { ... }   // now  (a < 0, same form)
```

Three changes, each load-bearing: the margin moves to the conservative side,
its size drops from the LP feasibility tolerance to the same "floating-point
dust only" constant `kForcedEps` that the forced-row flip already uses for an
identical exactness requirement, and the comparison moves to ROW space so the
admitted witness slack does not grow with `a`.

MEASURED before the fix, over the 434 curated instances at `-t 20` (`[LLP18]`
instrument recording `found`, how many hits needed the epsilon, and the largest
gap):

| quantity | value |
|---|---|
| instances reaching the test | 282 |
| ub-side certificates found | 2 344 |
| ub-side certificates the epsilon was DECISIVE for | **4** (momentum1_0_100, momentum1_50_50) |
| largest decisive gap | 9.2e-7 |
| lb-side certificates the epsilon was decisive for | **0** |
| `t_hi/a - bound` everywhere else | **exactly 0.0** |

So the loose test was admitting 4 uncertified pins, and the tightened test
keeps every other reduction because they are all exactly tight.

After the fix, on the two affected instances: `Dominated bnds` ub side
181 -> 177 (exactly the 4), `Pairs removed` 6158 -> 6154 / 3835 -> 3831,
objective 531439.997885 unchanged, 1 node unchanged. The 4 pins were not
changing the answer on this set -- the invalid certificate is removed, not a
demonstrated wrong optimum. ctest 207/207, all 8 reference node counts and
objectives unchanged.

### 1.9 FIXED 2026-09-09 · MEDIUM · elastic 0-pin fires on merely-small duals
`highs/bilevel/core/ll_presolve.hpp:1672-1677`

```cpp
else if (!ll_rows_[r].eq && hi[r] <= kPosTol)   // was (1e-7)
else if (!ll_rows_[r].eq && hi[r] <= 0.0)       // now
```

With `lo[r] >= 0` seeded from the sign constraint, `hi[r] <= 0` pins lambda_r
at 0 *as a consequence*; `hi[r]` in `(0, kPosTol]` only says it is small, and
committing `dead_row_[r] = 1` (lambda ub := 0 plus pair removal) then perturbs
stationarity by up to `hi[r] * max|D_ij|`, which no feasibility tolerance
bounds on a badly scaled row. `kPosTol` stays correct for the *positive* pin
above it, where it only decides whether a pinned value counts as nonzero.

MEASURED before the fix, over the 434 curated instances at `-t 20` (`[LLP19]`
instrument recording every 0-pin and its `hi[r]`):

| quantity | value |
|---|---|
| elastic 0-pins fired | 3 021 (3 instances) |
| pins with `hi[r] > 0` | **0** |

Free tightening: the slack was never load-bearing. ctest 207/207, all 8
reference node counts and objectives unchanged.

### 1.10 FIXED 2026-09-09 · MEDIUM · `lambda_fbbt_commit` can commit a negative ub
`highs/bilevel/core/ll_presolve.hpp:588-609`

```cpp
const Real col_lb = hgs_lb(model, col);
if (safe_ub < col_lb) safe_ub = col_lb;      // added
```

`fbbt_fixpoint` only reports infeasibility at `lo > hi + kCertEps`, so a
derived `hi[k]` in `[-1e-6, 0)` on a sign-constrained dual passes as feasible
and `safe_ub = hi[k] + kSafeMargin*(1+|hi[k]|)` writes a NEGATIVE upper bound
onto a `[0, inf)` column. Clamping to the column's own lower bound reads that
dust as what it is -- the dual pinned at its lb -- and is a no-op whenever the
derived bound is genuinely above it.

MEASURED before the fix, over the 434 curated instances at `-t 20` (`[LLP110]`
instrument recording every commit candidate and `safe_ub - col_lb`):

| quantity | value |
|---|---|
| instances reaching the commit | 434 |
| commits with `safe_ub < col_lb` | **0** |
| instances whose minimum `safe_ub - col_lb` is exactly `kSafeMargin` (1e-9) | **178** |

Inert today, but this is not a guard on an unreachable path: the path executes
on every run, and on 178 instances the commit lands exactly one FBBT ULP above
the crossing. ctest 207/207, reference values unchanged.

### 1.11 REFUTED 2026-09-09 · was MEDIUM (SUSPECTED) · duplicate `(row,col)` entries
> Conclusion CONFIRMED on review (0 duplicates in `ll_rows_` over 434
> instances, including on a hand-duplicated MPS). **Stated reason incomplete:**
> the dedup lives in the FREE-format parser only (`HMpsFF.cpp`). The
> fixed-format fallback (`FilereaderMps.cpp` -> `HMPSIO.cpp`) pushes
> duplicates with no check; they are caught downstream by `assessMatrix`,
> which either errors or SUMS them. So the protection is real but comes from
> a different place than the entry claims. Only `ll_rows_` was instrumented;
> `stat_rows_` was not.
`highs/bilevel/core/ll_presolve.hpp:1178-1234`; `highs/bilevel/data/ll_row_view.hpp:58-69`

The mechanism is real and worth recording: `fbbt_fixpoint`'s residual
(`rlo = act_lo - clo`) removes only ONE occurrence of a column, so a duplicated
entry leaves the other inside "the residual of the other variables" while the
pivot divides by a single coefficient. With coefficients `+1` and `-2` on the
same column that produces `hi[j] := 2*hi[j]`, an INVALID tightening whenever
`hi[j] < 0`.

The premise fails at the input: **the HiGHS MPS reader rejects duplicate
`(row, col)` entries outright**, and `-i <path>` resolves only to `.mps`/`.mps.gz`
(`highs/bilevel/data/file_handling.hpp:50`), so there is no other way in.
Demonstrated by splitting one COLUMNS entry of T1-6-3 into two lines:

```
WARNING: Column "C0000000" has duplicate nonzero 3 in row "R0000000": ignored
WARNING: COLUMNS section: ignored 0 undefined rows 0 duplicate cost values and 1 duplicate matrix values
```

and the model still loads with the same 345 nonzeros. Corroborated by direct
measurement: an `[LLP111]` instrument sorting each `FbbtRow`'s index list found
**0 duplicate entries in 868 row-set builds** (`ll_rows_` and `stat_rows_`) over
the 434 curated instances -- including on the hand-duplicated MPS above, which
is what proves the instrument would have seen one.

Nothing implemented. A defensive merge in `build_ll_row_view` would be dead
code guarding against an input the reader cannot produce.

### 1.12 MOOT 2026-09 · MEDIUM · mixing representative-valid and optimality-valid bounds
was `highs/bilevel/core/kkt_reformulation.hpp:1707-1723`

> The mixing site was inside the lazy SD path and `HBS_SD_CUT` itself was
> deleted with it (branch `sd-cut-cleanup`), so nothing composes the two
> validity classes any more. The underlying lesson is still worth keeping if a
> future path registers several providers: `DualBoundProvider`s differ in
> validity class (representative-valid = "SOME optimal dual satisfies this",
> vs optimality-valid), and composing them across links needs a joint-witness
> argument that `ll_presolve.hpp apply_dominated` stands down for.

`HBS_SD_CUT=1` mins the reachability provider's `M` into `link_u_ub[li]`, which
already holds the closed form. Both are representative-valid only ("SOME
optimal dual satisfies λ_r ≤ M"), are not committed as column bounds, and are
composed across links with no joint-witness argument — the hazard
`ll_presolve.hpp apply_dominated` stands down for. Fix: tag each
`DualBoundProvider` with its validity class and refuse to mix.

### 1.13 FIXED 2026-09-09 (latent) · MEDIUM · bound-source divergence between the two SD rows
`highs/bilevel/core/kkt_reformulation.hpp:962 vs 1610`

`add_exact_sd_row` now builds its bound-dual terms from
`hgs_lb/hgs_ub(model_, ...)`, the same source `build_sd_base_form` already
uses, instead of `data_.primal_vars.lb/ub`. `model_` is the authority because
it is the system actually solved; a strong-duality row built from bounds the
model no longer carries is not a valid inequality.

MEASURED before the fix, over the 434 curated instances at `-t 20` (`[P113]`
instrument comparing the two sources entry by entry at both build sites):

| quantity | value |
|---|---|
| builds reaching the comparison | 282 |
| entries compared | every `ll_var_with_lb`/`ll_var_with_ub` at both sites |
| divergences | **0** |

So the fix is behaviourally inert TODAY -- which is precisely what the entry
predicted ("they agree only because nothing currently writes a primal column
bound on `model_` after `ModelBuilder::hpr`"). It removes the latent split
rather than a live bug. ctest 207/207, reference values unchanged.

### 1.14 FIXED 2026-09-10 · MEDIUM, and it was a REPORTING disagreement, not a soundness bug · `biella1_0_100` reports Optimal and then fails HiGHS's own final check

`highs/lp_data/Highs.cpp:4647-4690` (the fix), `highs/util/HighsSparseMatrix.cpp:1231`
and `highs/lp_data/HighsLpUtils.cpp:3016` (the two routines), `biella1_0_100`.

`highs-bilevel -i biella1_0_100 -r lp-lp` printed a clean

```
  Status            Optimal
  Primal bound      10000000000
  Nodes             1
                    0 (row viol.)
```

and then HiGHS's own end-of-solve verification printed

```
ERROR:   MIP solver claims optimality, but with num/max/sum
         primal(1/3.8147e-06/3.8147e-06) infeasibilities
ERROR:   Setting model status to Solve error
```

Under 5.9's exit codes the run exited 4 (numeric) rather than 0, which is how it
was noticed at all.

**The offending entity: row 0** of the KKT MIP — an equality row, `lower =
upper = 1e10`, 7328 nonzeros, individual terms up to 7.4e9. Massive
cancellation down to 1e10.

**What each side computed for it** (measured with a temporary instrument that
printed both evaluations from the same solve, plus a 128-bit reference):

| | activity | residual vs. `upper` | verdict |
|---|---|---|---|
| true value (`__float128`) | `10000000000.000002` | `+1.907e-06` = 1 ulp | — |
| MIP, `calculateRowValuesQuad` | `10000000000.000002` | `+1.907e-06` | feasible |
| `Highs`, `productQuad` | `10000000000.000004` | `+3.815e-06` = 2 ulp | 1 primal infeasibility |

`ulp(1e10)` is `2^-19` = `1.9073486328125e-06`. The reported violation of exactly
`2^-18` is two of them. That is why it was a power of two.

**Mechanism.** Three of the obvious explanations really are refuted, and the
instrument confirmed each on the live run: the two sides hold the *same* `HighsLp`
(`solver.orig_model_ == &model_.lp_` printed as true), read the *same* bounds
(`1e10` on both sides — the "modified bounds" hypothesis via
`activeModifiedUpperBounds` is wrong), use the *same* tolerance, and the MIP's
cached `row_violation_` was *not* stale (re-running `solutionFeasible` on the
shipped data at the end of `Highs::run` reproduced the cached `0`).

The predicates are also identical, which is worth stating because it looks like a
likely culprit and is not. `HighsMipSolver::solutionFeasible` rejects when `value
> upper + tol` and then requires `value - upper <= tol`; `infeasibility()` in
`HighsUtils.h`, reached from `getVariableKktFailures`, computes an infeasibility
under the same `value > upper + tol` test and clamps the reported residual to
`tol` whenever that infeasibility is zero. Both therefore flag exactly when
`value > upper + tol` **and** `value - upper > tol`. (Both do absorb the
tolerance: `1e10 + 1e-6` rounds to `1e10 + 1ulp`, because `1e-6` is only ~5% above
the half-ulp `9.537e-07`. But they absorb it identically.)

The disagreement was entirely about the **row activity**, and it comes from two
routines that both call themselves quad while only one of them multiplies in quad:

```cpp
// HighsSparseMatrix::productQuad          -- the term is a DOUBLE product
value[this->index_[iEl]] += row[iCol] * this->value_[iEl];

// calculateRowValuesQuad                  -- the term is an exact two_product
row_value_quad[row] += static_cast<HighsCDouble>(col_value[col]) * value_[i];
```

`HighsCDouble::operator+=(double)` takes an already-rounded double, so
`productQuad` only accumulates in quad; every `a_ij * x_j` loses up to half an ulp
of the term first, and with terms at 7.4e9 those losses accumulate to a full ulp
at 1e10. `HighsCDouble::operator*(double)` uses `two_product`, so
`calculateRowValuesQuad` is a true double-double dot product — and on this row it
reproduces the 128-bit reference exactly.

The MIP accepted the incumbent using `calculateRowValuesQuad`
(`HighsMipSolverData::addIncumbent`), and `Highs::run`'s MIP tail then re-derived
the row activities with `productQuad` before handing them to `getKktFailures`.
One ulp of drift, straddling a threshold that sits 5% above half an ulp, was the
whole difference between `Optimal` and `Solve error`.

**Which evaluation described the true model: the MIP's.** The 128-bit reference
agrees with it bit for bit. The point genuinely sits 1 ulp above an equality row
whose bound is 1e10 — a *relative* residual of 1.9e-16, one machine epsilon. No
double vector can satisfy that row more closely, so the MIP's acceptance has no
hole here and this was never a soundness issue: it was the less accurate of the
two evaluations overruling the more accurate one.

**Fix** (`Highs.cpp:4683`, `Highs::callSolveMip`): use `calculateRowValuesQuad` for the row activities
the final check will judge. This is not merely a nudge that happens to clear
biella — with the same activity vector the two predicates are identical, so
`checkOptimality` can no longer contradict the MIP for *any* model. The MIP is
the thing that decided to report `kOptimal`; the final check must judge the point
on the numbers the MIP used.

One wrinkle the change has to carry: `productQuad` only required
`col_value.size() >= num_col_` whereas `calculateRowValuesQuad` requires an exact
match, and on the semi-variable path `solver.solution_` is a solution of `use_lp`
and carries the binaries appended by `withoutSemiVariables`. The leading
`model_.lp_.num_col_` entries are passed explicitly rather than resizing the
solution returned to the user. Without this, four unit tests fail — three in
`TestSemiVariables.cpp` (including `semi-variable-lower-bound` and
`semi-variable-file`) plus `get-fixed-lp-semi` in `TestMipSolver.cpp`, each on
`run()` returning `kError`. With it, ctest is 209/209.

**Verification.** Before: 6 of 10 serial runs exited 4. After: 8/8 serial `-r
lp-lp` runs exit 0, `Status Optimal`, 1 node, 1e10. Crucially the post-fix runs
land on the *same* incumbent that used to fail — the instrument still computed
`productQuad` separately and showed it still giving `10000000000.000004` and
still failing `solutionFeasible` at `3.814697265625e-06`, while the shipped
vector now matches the 128-bit truth. So the probe remained able to see the bug
had the fix not worked. All seven reference instances unchanged (nodes and
objective): 2AP05-1 19706/-38.8571428571, 2AP05-13 852/-74,
general20-20-10-20-20-4 509/-201.513513514, lseu-0.900000 20471/5891.1,
general20-30-20-20-20-8 3053/446.743969459, general30-30-30-20-20-9 773/83.5,
xuLarge1000-1 100/-127.771272802. A further 11-instance spread across the
curated set (every 40th, 60s each) produced no `Solve error` on any of them —
6 Optimal, 5 Infeasible. Note that the change cannot affect an Infeasible
outcome at all: it sits inside `if (solver.solution_objective_ != kHighsInf)`,
so it only runs when there is a primal solution to judge.

**Notes for whoever comes next.**

- The earlier "load-dependent" reading was a red herring in its diagnosis but
  correct in its observation. Root heuristics on this instance are on a wall-clock
  budget (cf. the xu coin-flip finding), so which of several 1e10-objective points
  becomes the incumbent is a path lottery. Some land on a true activity of `1e10 -
  1ulp`, where `productQuad` happens not to drift and the run passes. Nothing is
  load-*dependent* about the arithmetic.
- **`-r mip-lp` measured, both ways.** On `biella1_0_100` it cannot exhibit this
  at all: at `-t 1200` it reaches 240288 nodes with `Primal bound inf` — no
  incumbent is ever found, let alone accepted — and ends `Time limit reached`, so
  the MIP tail never runs with a solution to judge. (`-r lp-lp` finds the 1e10
  point at the root, in one node.) The fixed path was therefore exercised under
  `-r mip-lp` on instances that do finish: `2AP05-13` (Optimal, -74, matching its
  `lp-lp` reference) and `2AP05-16` (Optimal, -34), plus three that time out
  cleanly. No `Solve error` on any of them. Noted in passing and not pursued: the
  gulf between the two modes here is stark — `lp-lp` has the incumbent at the
  root, `mip-lp` has nothing after 240k nodes.
- **`productQuad` is still the less accurate routine**, and it is left alone here.
  It is vanilla, and it and its transpose twin have six other call sites,
  including HEkk proof generation (`HEkk.cpp:4548,4551`) and IIS
  (`HighsIis.cpp:711`), where changing the arithmetic is a much larger blast
  radius than this entry warrants. If it is ever worth doing upstream, the change
  is to form the term as `HighsCDouble(row[iCol]) * value_[iEl]` in both branches
  of both routines. Two remaining `productQuad` call sites can in principle show
  the same 1-ulp discrepancy in what they report: `assessLpPrimalSolution`
  (`HighsSolution.cpp:201`) and `Highs::elasticityFilterReturn`, which recomputes
  row activities the same way and then also calls `getKktFailures`
  (`HighsInterface.cpp:2369`) — i.e. the exact pattern fixed here, one function
  over.
- **Left alone, benign, noticed on the way.** On the post-fix biella run
  `info_.max_primal_infeasibility` is exactly `1e-06`, not the true residual
  `1.907e-06`: `infeasibility()` clamps the reported residual to the tolerance
  whenever the tolerance-based infeasibility is zero (upstream's #2653 comment).
  The MIP meanwhile reports `row_violation_ = 0`, so the `delta_max_bound_
  violation > 1e-12` test a few lines below `checkOptimality` still logs
  "Inconsistent max bound violation: MIP solver (0); LP (1e-06)". It is
  `highsLogDev`, so invisible at the default `log_dev_level`, and the two numbers
  are measuring different things by construction (a clamped residual against an
  unclamped violation), not disagreeing about the point. Worth knowing that
  `max_primal_infeasibility` landing exactly on the tolerance is the signature of
  that clamp having fired, not of a point sitting exactly on it.
- The model is badly scaled and HiGHS says so on load (`excessively large row
  bounds`, `Consider scaling the bounds by 1e-4`). An absolute `1e-6` feasibility
  tolerance on a row whose bound is 1e10 is *below the representation granularity
  of that row's own activity*. This fix removes the inconsistency between the two
  checks; it does not make the tolerance meaningful on such a row. A point whose
  true residual were 3 ulps would now be rejected by *both* — correctly by their
  own rules, and arguably wrongly by any relative standard.

---

## 2. Search, domain and node LP

### 2.1 FIXED 2026-09-09 · was HIGH, measured LOW · stale row-bound snapshot weakens vanilla FBBT
`highs/mip/HighsDomain.cpp:80` (snapshot), `highs/mip/HighsMipSolverData.cpp:3545-3552` (rounding)

`HighsDomain` snapshots `row_lower_/row_upper_` in its constructor, refreshed
only by `setupDomainPropagation()` (three call sites). `runSetup` rounds
integral rows' bounds AFTERWARDS, so the domain keeps the looser un-rounded
values and propagation uses them. Direction is safe (looser ⇒ relaxation), so
this is a strength regression, not a soundness bug.

Fixed in `4776c7bbf` (`computeRowActivities` re-seeds `row_lower_/row_upper_`
from the model). **The severity claim was overstated and is corrected here.**
The original entry said this undoes upstream's integral-row rounding for
"every ordinary MIP". It does not, at defaults:

| set | calls | calls with any differing row bound | discarded tightenings |
|---|---|---|---|
| 23 curated bilevel instances (`-t 20`) | 39 | **0** | **0** |
| 4 vanilla MIPs (flugpl, egout, gt2, rgn) | 24 | **0** | **0** |
| synthetic fractional-RHS MIP, `--presolve off` | 1 | 1 (5/5 rows) | 0 |

`HPresolve` already rounds integral rows' sides itself during
implied-integrality detection, and `setupDomainPropagation` rebuilds the domain
from that model, so by the time `runSetup`'s rounding runs there is nothing
left to round. **The stale snapshot only survives on the `--presolve off`
path.** The fix is still correct and still worth having — it is just not the
every-MIP strength regression this entry originally claimed.

The same instrumentation is positive evidence for the fix's own safety
argument: `domchgstack_`, `changedrows_` and `changedcols_` were empty at every
one of the 63 calls, so the `rowLowerPos_`/`changedrows_` reset never orphans a
live stack entry.

### 2.2 FIXED 2026-09-09 · HIGH · `resetToGlobalDomain` overwrites model row bounds
`highs/mip/HighsLpRelaxation.cpp:342-352`

Unconditionally pushes the domain's (stale, see 2.1) row bounds into the node
LP's MODEL rows, on every `resetLocalDomain` — including for plain MIPs, where
`loadModel` had just copied the correct rounded bounds.

### 2.3 FIXED 2026-09-09 · HIGH · `computeRowActivities` does not resync row-indexed state
`highs/mip/HighsDomain.cpp:1974`

Upstream's de-facto "the model changed, resize row-indexed state" hook resizes
`activitymin_/activitymax_/propagateflags_` but leaves the five fork-added
row-indexed vectors untouched. If `numRow` grows between the last
`setupDomainPropagation` and `computeRowActivities`, `propagate()` reads
`row_upper_[i]` past the end.

Fixed in `4776c7bbf`, together with 2.1 and 2.2: `computeRowActivities` now
re-seeds `row_lower_`, `row_upper_`, `rowLowerPos_`, `rowUpperPos_` and
`changedrowsflags_`, and clears `changedrows_`.

**Scope limit, found in review and recorded rather than fixed:**
`propagateflags_` is `resize`d (old values retained) and `propagateinds_` is
only `reserve`d, never cleared. Those are row-indexed too, and they are the
pair `propagate()` dereferences — so under this entry's own motivating
scenario a stale `propagateinds_` entry would index `propagateflags_` out of
range. Not reproducible today (sizes matched `numCol`/`numRow` at all 63
instrumented calls). Left alone deliberately: clearing them changes propagation
state on a path with no measured traffic. The in-code comment says so.

### 2.4 FIXED 2026-09-21 (first repair REVERTED 2026-09-09) · MEDIUM · all-columns-fixed prune rests on one guard
`highs/mip/HighsSearch.cpp`, `branch()`, the `branchingdecision.column == -1` block

**The premise stands; the attempted repair did not and was backed out.**

Premise: the prune (`opensubtrees = 0; result = kLpInfeasible`) is reached
whenever the complementarity block picks no candidate. `violation` uses
`std::fabs(value.primal)`, so a column pair whose primal side can go BELOW its
reference bound reports a violation while the primal-tight child is a no-op —
that pair is skipped, and if it is the only one the node is pruned. The
suggested fix was "refuse the prune when a pair is violated but no branchable
candidate was found."

That was implemented literally, as `result = kOpen; return result;`, and it is
**not safe**. Review found the state-machine violation:

- `branch()` asserts `opensubtrees == 2` on entry and itself sets
  `branchingdecision.column = -1`. The guard returned without restoring either.
- That was the ONLY `result = kOpen` assignment in `branch()`'s body. Every
  other exit sets `opensubtrees = 0` or leaves 2 with a real decision installed.
- `dive()` passes the value through; `diveWorker` stops only on `kSubOptimal`;
  so the plunge loop calls `backtrackPlunge`, whose entry precondition is
  `assert(opensubtrees == 0)`.
- `backtrackPlunge` then skips its `while (opensubtrees == 0)` loop, falls into
  the sibling-flip, sets `opensubtrees = 0`, and calls
  `pseudocost.getScoreDown/Up(-1, …)` and `localdom.changeBound({… column =
  -1 …})` — which READS `col_lower_[-1]` and WRITES `colLowerPos_[-1]`.

Net effect if ever reached: the node is closed after a garbage second child, its
remaining feasible region is discarded, and a wrong optimum is reported *as
Optimal* — plus an out-of-bounds write. Forced reproduction on an instrumented
copy: `2AP05-13` returned -71.4 in 497 nodes against a correct -74 in 779.

Not a live bug on any measured run: the enclosing `branchingdecision.column ==
-1` block was reached ZERO times across 45 curated bilevel instances, and the
reproduction required forcing the return. Reverted anyway — a latent
state-corrupting guard on an unreachable path is strictly worse than the bare
prune it replaced.

Two further defects in the reverted hunk, worth recording:

- Its comment claimed the return "cannot loop, because the caller only
  re-enters after a bound change." False: `currentNodePruned()` is
  `opensubtrees == 0`, so the plunge loop re-enters `dive()` on the SAME node
  with no bound change. Only the (buggy) `backtrackPlunge` consumption
  terminated it.
- Declining to prune without supplying a disjunction leaves no way to make
  progress on the node, so it did not achieve what 2.4 asks for even setting
  the corruption aside.

**If revisited**, the guard must supply a disjunction — branch on the violated
pair's dual column (`λ ≤ 0` vs `λ ≥ ε`) — or defer the node properly via
`currentNodeToQueue(nodequeue)` followed by `opensubtrees = 0`, so the backtrack
precondition holds. Note the queue route risks livelock: a requeued node returns
with the same LP, the same violated pair and the same absent candidate. A
comment at the call site records this. Neither route is worth building on a path
with zero observed traffic.

**FIXED 2026-09-21, upstream of the prune.** The repair lives in the
complementarity CANDIDATE loop, not at the prune: when the no-op guard finds
the standard primal-tight child already implied (`col_upper <= bound_val` /
`col_lower >= bound_val` for the pair's side), it now FLIPS the pin to the
opposite side whenever that side still tightens, instead of `continue`. The
flipped pin plus the existing bound on the original side genuinely enforces
`residual = 0`, so a violated pair always yields a branchable candidate and
the prune can no longer swallow one. This supplies the disjunction the
reverted guard could not: both children strictly tighten, no state-machine
changes (the sibling flip installs `{compl_sibling_col, kUpper, 0}`
unconditionally, independent of the first child's boundtype, so the flipped
pin composes with the existing pair-branch machinery). If NEITHER side
tightens the pair really is decided and the skip is correct. Verified: build
+ 53/53 ctest, spot checks byte-identical to the cleanupstack2-300 baseline
(biella1/ex9/interKP-100-100-2-1/mushroom-best objectives and node counts).

### 2.5 FIXED 2026-09-09 · MEDIUM · node re-evaluation drops row pins
`highs/mip/HighsSearch.cpp`, the all-integers-fixed `lpCopy` fallback

The fallback built `lpCopy` with `changeColsBounds` only, never applying
`localdom.row_lower_/row_upper_`, and `changedrows_` was already consumed. Any
row-active pin on the path was silently dropped, so the node was re-evaluated on
a relaxation of itself.

Fixed by adding the matching `lpCopy.getLpSolver().changeRowsBounds(...)`.
Reviewed and confirmed: `loadModel()` gives exactly `numRow` model rows so the
index space is right, the guard mirrors `resetToGlobalDomain`, and
`localdom.row_*` can only be TIGHTER than the model (`changeRowBound` clamps
rather than loosens), so this cannot relax the node. Retained through the 2.4
revert — the two shipped in one commit but are independent.

Behaviour-neutral on the reference set; like 2.4's block, the fallback is
rarely entered.

### 2.6 CLOSED 2026-09-09 · premise REFUTED · `allDeletedBasic` and the root basis
`highs/mip/HighsLpRelaxation.cpp`, `removeWorkerSpecificRows` / `removeCuts`

The structural reading is right — `removeCuts` does skip `setBasis(basis)`
whenever a deleted cut row was non-basic — but on the
`removeWorkerSpecificRows` path that can never happen, so the restored root
basis is never discarded and `optimizeLp()` never starts cold there.

PROOF. `firstrootbasis.row_status` is sized to EXACTLY `mipsolver.numRow()` at
all three assignment sites (`basisTransfer`, and both arms of the
`evaluateRootNode` save — whose "keep the current basis" arm is itself guarded
by `getLp().numRows() == mipsolver.numRow()`). `removeWorkerSpecificRows` then
does `root_basis.row_status.resize(numRows(), kBasic)` with
`numRows() >= mipsolver.numRow()`, so every CUT row comes back `kBasic` — and
the delete mask only ever marks cut rows (`getNumModelRows()` is literally
`mipsolver.numRow()`). `allDeletedBasic` is true by construction.

MEASURED with an `[i26]` instrument printing `basis.valid`, the basic /
non-basic split of the deleted rows, and the verdict, on every
`removeWorkerSpecificRows` → `removeCuts` call:

| build | runs | wsr calls | deleted non-basic | basis discarded |
|---|---|---|---|---|
| Release, `--parallel=on --threads=8` | 5 instances | 11 | 0 | 0 |
| Release, 8 seeds × 8 instances | 64 | 91 | 0 | 0 |
| Debug (`-DDEBUGSOL=ON`, asserts live) | 10 instances | 11 | 0 | 0 |

No code change. The `allDeletedBasic` guard itself STAYS: it was added
(246a8d9cd) for the retracted-provisional-SD-cut path, where the deleted rows
genuinely are non-basic and the compacted basis genuinely is inconsistent.

### 2.7 MOOT 2026-09-09 · the `kLocal` guard cannot be missing
`highs/mip/HighsLpRelaxation.cpp`, `removeWorkerSpecificRows`

`LpRow::Origin::kLocal` does not exist. `df4d86243` ("mip: delete the
node-local cut delivery mechanism", 2026-09-08, an ancestor of this branch)
removed the enumerator "and every branch that tested for it … the
`performAging` and `removeObsoleteRows` skips, `resetAges`". The enum is now
`{kModel, kCutPool}`; the finding describes the pre-`df4d86243` tree.

The "three siblings" also do not carry the guard attributed to them:
`performAging` and `resetAges` have the SAME `assert(origin == kCutPool)` as
`removeWorkerSpecificRows`, and only `removePoolCuts` has an
`origin != kCutPool` skip — which is about pool identity, not locality.

The assert is unreachable: `loadModel` pushes exactly `num_row_` `kModel` rows
first and every later row is appended behind them, so no index in
`[getNumModelRows(), numRows())` is ever a model row. Confirmed on a Debug
build with assertions live: 11 `removeWorkerSpecificRows` calls across 10
parallel-MIP runs, zero assertion failures. No code change.

### 2.8 FIXED 2026-09-09 · MEDIUM (latent) · unguarded index into `changedcolsflags_`
`highs/mip/HighsDomain.h`, `removeContinuousChangedCols`

```cpp
for (const auto& pair : ...row_pairs) {                                 // was
  if (changedcolsflags_[pair.second] == 2) ...
const HighsInt num_flags = (HighsInt)changedcolsflags_.size();          // now
for (const auto& pair : ...row_pairs) {
  if (pair.second < 0 || pair.second >= num_flags) continue;
```

PREMISE CHECK — an out-of-range `pair.second` is NOT reachable, so this is
defence in depth, not a repair. `remapComplementarityPairs` rebuilds
`row_pairs` from `orig_model_` on every (re)presolve and only emits a pair
whose dual column came out of the presolved column map, while `HighsDomain`'s
constructor sizes `changedcolsflags_` to the same model's `numCol()`.
Instrumented over the full curated set:

| quantity | value |
|---|---|
| curated instances run (`-t 8`) | 434 |
| runs reaching the `row_pairs` loop | 217 |
| out-of-range `pair.second` | 0 |
| `changedcolsflags_.size() != numCol` | 0 |

Guard rather than assert, matching what every other `row_pairs` consumer
already does (`propagateComplementarity` skips `lam < 0 || lam >= numCol`;
the cutoff probe and the remap both bounds-check), so a future slip costs a
weaker flush rather than a heap index.

### 2.9 FIXED 2026-09-09 · MEDIUM (latent) · `slackLower/slackUpper` returned node-local bounds
`highs/mip/HighsLpRelaxation.cpp`

For a `kModel` row they returned the LP relaxation's row bounds, which
`flushDomain` overwrites with a row-active complementarity pin — a NODE-LOCAL
reading — and `HighsTransformedLp` feeds them into GLOBALLY pooled cuts. They
now read `globaldom.row_lower_/row_upper_`: the baseline
`rowBoundsLocallyModified()` already uses for dual proofs, and the same source
`HighsTransformedLp` already uses for column bounds.

The reported inertness HOLDS, verified rather than assumed:
`HighsTransformedLp` is constructed at exactly one site
(`HighsSeparation.cpp:297`), and in `compl_mode` the only registered
separators are `HighsComplementarityCuts` and `HighsSdCapBoundCuts` — both
ignore the argument outright (`HighsTransformedLp& /*transLp*/` and
`(void)transLp;`). So this is correct-by-construction rather than a repair of
observed misbehaviour, and the call-site comment says so. Reference node
counts unchanged.

### 2.10 REVERTED 2026-09-09 · MEDIUM · column-pair rule 2 trigger, scale-aware margin tried and backed out
`highs/mip/HighsDomain.cpp`, `propagateComplementarity`

> **Implemented, measured, and reverted by owner decision.** It had a measured
> COST and no measured benefit, and the derivation behind it is contested (see
> the open question at the end of this entry, which is the durable part of the
> finding). The bare `col_lower_[lam] > feastol` trigger stands. Anyone
> revisiting this should settle the scaling direction FIRST — the evidence
> below says "symmetric with the row-pair rules" is probably the wrong
> symmetry — rather than re-implementing the same margin.
>
> The `maxAbsColCoef` vector added to `HighsMipSolverData` to support it went
> with the revert; it had no other consumer.

What was tried: rule 2 fired on a bare `col_lower_[lam] > feastol`; the change also required
`> feastol * max(1, 10 * lam_scale)` with
`lam_scale = max(1, maxAbsColCoef[lam])`, matching both row-pair rules.

MEASURED, and the measurement does NOT flatter it. Deterministic A/B on a
73-instance stratified sample (every 6th curated instance, `-t 90`), pre vs
post built from the same tree:

| quantity | pre | post |
|---|---|---|
| solved to Optimal | 52 / 73 | 52 / 73 |
| of those, identical node count | — | 50 / 52 |
| `lseu-0.900000` | 29136 nodes | 47479 nodes (+63%) |
| `neos-2746589-doon_0_100` | 1 node | 0 nodes |

The other 14 instances whose node count moved are all TIME-LIMIT runs, where
the count is a wall-clock artifact: three repeats of `p0201-0.500000` on ONE
binary give 141195 / 150891 / 143257 nodes, a spread wider than the pre/post
gap on every one of them.

Where the margin bites: over 81067 rule-2 firings logged across the same 73
instances (`HIGHS_COMPL_PROP_VERBOSE`), the SMALLEST `col_lower_[lam]` at
firing time is 1.05e-3 — a thousand times the bare `feastol` trigger and a
hundred times the new `10*feastol` floor. The margin is therefore inert on any
column with inf-norm below ~105, and reaches the firing population only on
big-coefficient columns. `lseu-0.900000` is exactly that case. The
eps-complementary cascade the row-pair incident produced was NOT reproduced
here: no wrong answer, no lost incumbent, no change in what is solved.

OPEN QUESTION left behind. The row-pair margin GROWS with row scale because
its certificate is a row ACTIVITY, whose absolute error scales with
`max|a_ij|`. Rule 2's certificate is a bound on the dual VARIABLE, and an
error eps in the stationarity row maps to `eps/|a_ij|` in lambda — which
argues the column margin should SHRINK, not grow, with the column's inf-norm.
Implemented as specified (symmetric with the sibling), and that asymmetry is
the likely reason `lseu-0.900000` loses. Note the inverted form is NOT an
obvious improvement either: dividing by the column norm makes the trigger MORE
permissive on big-coefficient columns, i.e. it fires more often — the
direction the row-pair hardening was introduced to move away from. Neither
form currently has evidence behind it, which is why the change was reverted
rather than flipped.

---

## 3. PADM

### 3.1 FIXED 2026-09-09 · HIGH · exit-code mapping holes throw away incumbents
`highs/bilevel/padm/padm_heuristic.hpp` — `padm_1st_exit_code_to_status_code`,
`padm_2nd_exit_code_to_status_code`

The mappers handled only OPTIMAL / INFEASIBLE / UNBOUNDED / TIME_LIMIT /
SUBOPTIMAL (plus INFEASIBLE_OR_UNBOUNDED and NUMERIC on the 1st). `hgs_status`
can also return LOADED (kNotset), ITERATION_LIMIT, SOLUTION_LIMIT and
USER_OBJ_LIMIT (kObjectiveBound / kObjectiveTarget); every one of those hit
`default:` and threw out of `resume()`. The caller (`padm_root_giveup`) catches
and returns an EMPTY candidate, so an incumbent already standing in
`best_upper_bound_` was silently discarded because the LAST sub-solve came back
with an unlisted status.

Both mappers are now TOTAL: every enumerator is named, the limit-style codes
map to `TIME_LIMIT_REACHED` (the loop's existing "stop here and report what you
have" exit), and the post-switch fallthrough returns the same rather than
throwing, so a future `MIPSolverExitCode` enumerator cannot cost an incumbent
either. **That claim does NOT extend one frame up — see 3.11.** The 2nd
mapper additionally gained INFEASIBLE_OR_UNBOUNDED (→ the like-named status,
NOT `INFEASIBILITY_DETECTED`: the 1st-model eps-optimality certificate reasons
about a PROVEN infeasibility and this status proves neither side) and NUMERIC.

`OUT_OF_MEMORY` maps to `TIME_LIMIT_REACHED`, not to `StatusCode::OUT_OF_MEMORY`
— that status is not one of `DefaultTerminator::terminate`'s stop conditions,
so returning it would leave the ADM loop RUNNING. (Same hole exists for
`StatusCode::NUMERIC`, which the 1st mapper already produced before this
change; see 3.6.)

MEASURED: INERT on the sample. A temporary instrument on exactly the
newly-mapped branches (removed before commit) fired 0 times across 62 curated
instances at TL 60 and 0 times on the eight reference instances. ctest 207/207,
all eight reference instances identical in nodes and objective. The fix is
correct and cheap, but no in-sample solve was reaching the holes.

### 3.2 REFUTED 2026-09-09 · was HIGH · tick budget armed only at iteration 0
`highs/bilevel/padm/padm_heuristic.hpp` — `probe_tick_clamp`, `remaining_time`

The observation is accurate: `probe_tick_clamp` returns 0 once
`iteration_ != 0`, so from the second alternation on no sub-solve carries a
tick clamp and `remaining_time` hands HiGHS the whole remaining `-t`. It is
not a defect, for three reasons.

1. **Overrunning the tick budget inside a sub-solve is DETERMINISTIC.** Ticks
   are reproducible work counters. A sub-solve that consumes 3x `tick_limit()`
   consumes the same 3x on every machine, and the terminator then stops the
   loop at the same alternation everywhere. The tick budget being *soft*
   between alternations costs wall clock, not reproducibility. The ONLY
   nondeterministic outcome is the wall limit truncating a sub-solve — and
   that is the thing to measure.
2. **It does not happen.** An instrument reporting every sub-solve that
   returned TIME_LIMIT, with the iteration number, fired ONCE across 62
   curated instances at TL 60 — at `iter=0`, `clamp=1`, i.e. the deterministic
   probe clamp doing exactly its job (`arm_tick_clamp` → kInterrupt →
   TIME_LIMIT). Zero wall-clock truncations at `iteration_ >= 1`.
3. **The obvious fix is a strict loss.** Clamping each sub-solve at
   `tick_limit() - ticks_used()` would truncate, and therefore DISCARD, the
   one alternation the terminator would have accepted had it been allowed to
   finish — converting a productive last iterate into nothing, in exchange for
   a determinism property that measurement says is not being lost.

The probe is a PROGRESS probe ("did the first alternation land"), which is
meaningless past iteration 0 by construction. The "MIP 1st block skips the
clamp" half is also deliberate and documented at `arm_tick_clamp`: a MIP 1st
block solves its node LPs on internal `Highs` instances whose ticks the outer
counter never sees, so the clamp could not fire there.

Not implemented.

### 3.3 REFUTED 2026-09-09 (monotonicity half FIXED as 3.9) · was HIGH · wall-clock `prep_total` clamps every tick budget
`highs/bilevel/core/solver.hpp` — `solve()` / `run_native_bnb`

Accurate as a description, but `bnb_budget = time_limit - prep_total` is the
DESIGN, not a leak. `-t` bounds total wall clock; the B&B gets whatever
preparation left over; and `docs/determinism.md` states the contract
explicitly — the wall cap is *truncate-only*, so "runs stay reproducible
wherever it does not bite, and where it does bite the alternative was violating
the caller's time limit". A tick budget cannot denominate a wall-clock
contract. Removing the clamp would reinstate the two failures determinism.md
records (neos-3754224-navua_0_100 reporting 396.63s against `-t 300` and being
SIGKILLed; neos-3754480-nidda_0_100 throwing out of the node heuristic).

The one genuinely wrong part of this entry was `system_clock`, and that is
fixed under 3.9. Nothing else implemented.

### 3.4 PARTLY REFUTED, remainder FIXED 2026-09-09 · MEDIUM · SUBOPTIMAL iterates accepted as feasible
`highs/bilevel/padm/padm_heuristic.hpp` — the two mappers,
`eval_bilevel_feasible`; `highs/bilevel/padm/padm_reformulation.hpp` —
`first_model_primal_infeasibility`

**The cancellation half is REFUTED.** `model_1st_` is built by
`ModelBuilder::hpr` — the full high-point relaxation, with EVERY upper- and
lower-level primal row hard. The penalty acts on the strong-duality gap in the
objective, never on the rows. So every slack is ≥ −(LP primal feasibility
tolerance) and every dual is ≥ 0 by its column bound, which makes each
`λ_i · slack_i` term non-negative: a gap of zero forces every term to zero
instead of letting a positive and a negative one cancel. There is no
unbounded cancellation to exploit.

Precision added in review: "every term non-negative" holds for `<=` LL rows,
whose λ column is built `[0, ∞)`. An EQUALITY LL row gets a FREE λ column
(`ModelBuilder::ll_dual_variables_for_primal_constraints`), so its term is
sign-indefinite. It is still bounded by `|λ_i| · feastol`, since the row is
hard and its slack cannot exceed feasibility tolerance — so the finding's
actual claim, unbounded cancellation hiding an infeasible point, remains
refuted. The blanket wording just is not exact.

**The SUBOPTIMAL half is real, and is exactly the case where that premise
fails.** `SUBOPTIMAL` is HiGHS `kUnknown`: a point HiGHS did not certify, so
its primal feasibility — the thing the refutation above rests on — is not
guaranteed. Fixed by CHECKING the premise instead of assuming it: the mappers
latch `last_solve_uncertified_` on SUBOPTIMAL (cleared by the next OPTIMAL 1st
solve), and `eval_bilevel_feasible` rejects an otherwise-feasible verdict when
that flag is set AND the 1st model's `max_primal_infeasibility` exceeds 1e-6.
Gated on the flag so the healthy loop pays nothing (the check is one
`getInfo()` read, on the SUBOPTIMAL path only).

MEASURED: INERT on the sample — no instance in the 62-instance run at TL 60
printed either suboptimality warning, so the flag never latched. In-tree the
exposure was already nil (`trySolution` is a hard gate); this closes the
standalone path.

### 3.5 FIXED 2026-09-09 · MEDIUM · `compute_hpr_bound_` can be an invalid bound
`highs/bilevel/padm/padm_heuristic.hpp` — `compute_hpr_bound_`;
`highs/bilevel/padm/padm_reformulation.hpp` — `first_model_is_plain_hpr`

Solved `model_1st_` at penalty 0 and called the result a valid HPR lower bound
— but `model_1st_` may already carry an objective cut
(`add_or_update_objective_cut`, e.g. the greedy-first cut armed on the
persistent instance) and imposed integrality (`impose_integrality`). Both
RESTRICT its feasible set relative to the HPR, so the optimum moves UP and can
exceed the bilevel value: an invalid lower bound, and an invalid
"HPR infeasible ⇒ bilevel infeasible" verdict with it. Class default is `true`;
only the in-tree call sites passing `false` were keeping it out of the log.

`PadmReformulation::first_model_is_plain_hpr()` exposes the precondition
(`!has_objective_cut_ && !mip_1st_`) and `compute_hpr_bound_` now skips —
loudly — when it does not hold, rather than publishing a bound it cannot
justify.

MEASURED: INERT in-tree by construction (every in-tree caller passes
`compute_hpr_bound(false)`, so the function is not reached). ctest 207/207 and
the eight reference instances identical. This closes the standalone path.

### 3.6 FIXED 2026-09-09 · MEDIUM · NUMERIC guard uses the caller's tightened tolerance
`highs/bilevel/padm/default_terminator.hpp` — `terminate`;
`highs/bilevel/padm/padm_heuristic.hpp` — the improvement-phase tail

Three separate defects, all around the same status.

1. **The guard reused the ACCEPTANCE tolerance as a NOISE threshold.** Every
   in-tree caller sets `strong_duality_error_tol(1e-8)`, an order of magnitude
   below HiGHS's own primal feasibility tolerance, so a −1e-7 relative gap from
   ordinary round-off aborted the run as NUMERIC. The guard now takes
   `max(strong_duality_error_tol(), 1e-6)`: a caller may still ask for
   something LOOSER, never for something below the tolerance the sub-solves
   themselves work to.
2. **`StatusCode::NUMERIC` was not a terminal status.** It is not one of the
   codes `terminate` stops on, so a numerically failed `solve_1st` left the ADM
   loop RUNNING and `update_2nd()` built the next dual block on a solution
   HiGHS had disowned. Added to the terminal list. (This became reachable from
   BOTH blocks once the mappers were made total — see 3.1 — which is the
   interaction that entry warned about.)
3. **NUMERIC skipped the improvement-phase tail** that restores
   `ul_objective_value_` from `best_upper_bound_`, so a run with a perfectly
   good incumbent from an EARLIER clean iterate reported the failed iterate's
   objective. NUMERIC added to that list too: an incumbent does not stop being
   an incumbent because a LATER solve went numeric.

MEASURED: INERT on the sample. ctest 207/207, eight reference instances
identical in nodes and objective, 62-instance sample at TL 60 unchanged in
node count, objective and status on every instance.

### 3.7 PARKED 2026-09-09 (documented, not changed) · MEDIUM · `max_iteration` silently sets a second option
`highs/bilevel/padm/options.hpp` — `max_iteration`

The side effect is real: `max_iteration(n)` also assigns
`min_unimproved_obj_iteration_ = n`. But "fixing" it makes the option DEADER,
not livelier, so it stays — with a comment on the setter, so it is no longer
silent.

`reset_impl()` already sets `min_unimproved_obj_iteration_ = max_iteration_`,
and no caller anywhere in the tree sets it independently. So the stability stop
is today reachable at exactly one point: the iteration where
`unimproved_obj_iteration_` reaches `max_iteration` — one step before
`MAX_ITER_REACHED` would have fired anyway. Decouple the setter and the field
keeps the reset default of 10000 while `max_iteration` is 200, so the stop
becomes reachable at NO iteration. Giving it a meaningful standalone default
(3? 5?) is a heuristic tuning change with no evidence behind it and every
chance of a regression, and the default PADM mode (3, objective-cut
improvement) routes both branches into `begin_improvement_round()` anyway, so
the difference is nil outside `-P stationary`.

Not implemented; the setter now documents what it does and why.

### 3.8 FIXED 2026-09-09 · MEDIUM · sub-second budgets truncate to zero
`highs/bilevel/padm/options.hpp` — `time_limit`

`std::chrono::seconds` has an integral representation, so the single
`IntValue` setter turned every sub-second cap into 0 — and 0 makes
`remaining_time()` return 0, which makes `solve_1st`/`solve_2nd` short-circuit
to TIME_LIMIT on their `time_limit <= kMinSolveSecs` pre-check. Callers were
only avoiding it through `std::max(Real(1), ...)` guards at the call sites.

A `Real` overload now stores the duration at full precision, so
`time_limit(Real(0.5))` means half a second. The existing
`time_limit(IntValue(n))` call sites bind the integral overload by exact match
and are unchanged.

NOTE for anyone chasing a sub-second PADM cap end to end: this fixes the
SETTER, not the whole path. `KktHeuristics::padm_compute_root` still floors its
own `time_cap` at `std::max(Real(1), ...)`, deliberately — that guard exists
because HiGHS aborts the simplex at iteration 0 for a ~0 limit
(`kNotset` → `kError` → throw; see `docs/determinism.md`). It was NOT removed.

MEASURED: INERT — no existing call site passes a sub-second value. ctest
207/207, reference set identical.

### 3.9 FIXED 2026-09-09 · MEDIUM · `system_clock` is not monotonic
`highs/bilevel/core/time_traits.hpp`, `highs/bilevel/core/solver.hpp`,
`highs/bilevel/padm/padm_heuristic.hpp`,
`highs/bilevel/padm/default_terminator.hpp`

All PADM and solver-phase deadline arithmetic used `system_clock`; an NTP step
backwards inflates `remaining_time`, forwards fires the terminator's hard wall
stop early. `PadmPortfolio` and `BilevelRounding`/`BilevelFj` already used
`steady_clock`, so the two disagreed about "now".

All 20 sites switched to `steady_clock` (`TimeTraits::TimePoint`, solver.hpp's
duplicate local `TimePoint` alias, and every bare `system_clock::now()` in
`solve` / `run_native_bnb` / `resume` / `compute_hpr_bound_` /
`remaining_time` / `terminate`). Safe as a drop-in because every one of those
time points is used ONLY as one end of a duration: audited for `to_time_t` and
any calendar formatting — there is none.

MEASURED: INERT, as expected on a machine whose clock does not step. ctest
207/207, all eight reference instances identical in nodes and objective.

### 3.10 FIXED 2026-09-09 · LOW · `padm_time_limit_` / `padm_max_iteration_` have no setter
`highs/bilevel/core/options.hpp` — read and printed, permanently 0.0 and 200,
the only two PADM fields in `Options` without a setter while the six siblings
all had one. Lost in a rebase. Both restored (`padm_time_limit(Real)`,
`padm_max_iteration(Count)`).

Done together with 3.8, which is what makes them honest: without the `Real`
`time_limit` overload, `padm_time_limit(0.5)` would have been truncated
downstream. The `padm_time_limit_ == 0.0` SENTINEL ("10% of the B&B limit")
is documented on the setter so a caller does not read it as "no time".

MEASURED: INERT — no caller uses either setter yet; they exist for
parameterising PADM from an option set or through the HiGHS solver.

### 3.11 FIXED 2026-09-10 · MEDIUM · `hgs_status` still throws, one frame above the mappers
`highs/bilevel/data/highs_model_ops.hpp` (`hgs_status`), feeding
`highs/bilevel/padm/padm_heuristic.hpp` (both exit-code mappers)

Found reviewing the 3.1 fix, which is real but incomplete. The two mappers are
now total over `MIPSolverExitCode` — but they are FED by `hgs_status`, which is
not total over `HighsModelStatus` and still throws a `DefaultException` on
`kMemoryLimit`, `kHighsInterrupt`, `kModelEmpty`, `kLoadError`, `kModelError`,
`kPresolveError` and `kPostsolveError`.

That throw leaves `solve_1st`/`solve_2nd` (which rethrow after disarming the
tick clamp), unwinds out of `resume()`, and is caught by `padm_root_giveup`,
which returns the EMPTY candidate — the identical lost-incumbent outcome 3.1
set out to fix, one frame further up. `kModelEmpty` and `kHighsInterrupt` are
both latent for PADM sub-solves today.

Consequence for 3.1's own text: `OUT_OF_MEMORY` is UNREACHABLE. Presolve OOM
sets `kMemoryLimit` with `HighsStatus::kError`, so `hgs_check` throws inside
`hgs_optimize` before any mapper runs; the MIP path ends at `kMemoryLimit`
too. No `HighsModelStatus` maps to `MIPSolverExitCode::OUT_OF_MEMORY` at all,
so that `case` is dead code. The reasoning recorded in 3.1 for choosing
`TIME_LIMIT_REACHED` over it is still correct — it is simply moot.

**FIXED** by `hgs_status_or(model, fallback)`, used at the three PADM
sub-solve sites only (`solve_1st`'s MIP-start probe and both `solve_*`
returns), with `NUMERIC` as the fallback. `NUMERIC` is the right choice on
both counts that matter: `DefaultTerminator` treats it as a stop condition, so
the ADM loop ends rather than spinning, and backlog 3.6 already added it to
the incumbent-restoring tail, so `ul_objective_value_` is still restored to
`best_upper_bound_`. It is also the honest description of `kModelError` /
`kMemoryLimit`, which `TIME_LIMIT_REACHED` would not be.

Written as a `try`/`catch` rather than a seven-case list, so a future upstream
enumerator cannot cost an incumbent either.

MEASURED, by injecting a throw at the Nth `hgs_status` call on
`2AP05-13 -P improve` and comparing the pre-fix rethrow against the fix:

| injection point | pre-fix | post-fix |
|---|---|---|
| N = 3, 5, 9 — before any incumbent exists | `padm-root --` | `padm-root --` |
| **N = 12, 16, 20, 30** | **`padm-root --` (LOST)** | **`padm-root -64.0000` (KEPT)** |
| N = 50, 100 — after PADM has finished | `-64.0000` | `-64.0000` |

The outer rows are the control: the fix correctly makes NO difference when
there is no incumbent to save, or when the failure lands after PADM is done.
Only the middle window — an incumbent already recorded, then a later sub-solve
returning an unmappable status — diverges, which is exactly the scenario this
entry describes. A first attempt at this measurement injected at N = 3-9 only,
saw both arms lose the candidate, and would have "shown" the fix was inert;
the instrument has to reach the state the bug needs.

**Do NOT fix this by making `hgs_status`'s `default:` return a status instead
of throwing.** It has 13 call sites and only one is PADM; the other twelve
(`strategy_cuts`, `bilevel_greedy`, `bilevel_rounding`, five in
`kkt_reformulation`) compare the result against `OPTIMAL`, so a non-throwing
default would convert `kModelError`/`kLoadError` from a surfaced error into a
silent "not optimal" branch. The fix has to be scoped to the PADM sub-solve
path — e.g. a `hgs_status_or(model, fallback)` used only there.

### 3.12 FIXED 2026-09-17 · MEDIUM · `HIGHS_COMPL_PROBE` bit 0 has no consumer

Fixed on `probe-efficiency`: bit 0 now gates the column loop, its pre-sniff, its fallback and its share of the propagation sweep, so `=2` is row pins only.  Original report:
`highs/mip/HighsMipSolverData.cpp:1132, 2154`

The knob is documented as a bitmask whose bit 0 selects column-pair probing and
bit 1 row pins. Bit 0 is never tested. The only guards are `!(mode & 3)` — true
for EITHER bit — and `& 4`; the column-pair loop itself has no guard at all.
(The single `& 1` in that file belongs to `complRedcostMode`, a different knob.)

So `HIGHS_COMPL_PROBE=2`, meaning "row pins only", still runs full column-pair
probing. Any ablation on bit 0 measures something other than what it claims.

NOT currently harmful: `runs.db` shows the recorded runs used 0, 3 and 7 only,
all of which behave correctly under `& 3`, so no past conclusion depends on it.
Latent for whoever tries `=2` next.

Fix: guard the column-pair loop on `& 1`, or correct the documentation to say
the low two bits are a single on/off.

### 3.13 FIXED 2026-09-20 · LOW · `HBS_PLUNGE=0` means plunge length 1, not "off"
`highs/mip/HighsMipSolver.cpp:1455-1457`

`env_plunge = env_plunge_set ? std::max(1, std::atoi(...)) : 0`, and
`env_plunge_set` was presence-based. Setting `HBS_PLUNGE=0` therefore took the
forced branch with a limit of 1 rather than disabling plunging. Reachable on the
plain serial default path.

Fixed with the env-parsing pass: parsed via `hbs_env_int`, and `0`/`off` now
means "no override" (the adaptive default, same as unset) — the first of the
two suggested resolutions. ctest 40/40; behaviour changes only for a run that
explicitly set `HBS_PLUNGE=0`, which no recorded run ever did.

---

## 4. Heuristics

### 4.1 FIXED 2026-09-09 · HIGH · the heuristic hook chain can throw across the MIP search
`highs/bilevel/core/kkt_reformulation.hpp` (`HeurHookAdapter::runHeuristics`),
`highs/bilevel/core/kkt_heuristics.hpp` (`root_lp_heuristics`,
`root_done_heuristics`), `highs/mip/HighsMipSolverData.cpp`
(`queryExternalSolution`)

The original statement cited the user-solution callback lambda at
`kkt_reformulation.hpp:1552-1560`. The `heuristics-rework` merge replaced that
mechanism and the defect MOVED, and grew, to the hook chain
`queryExternalSolution -> HighsMipHeuristicHook::runHeuristics ->
HeurHookAdapter::runHeuristics -> KktHeuristics::run_heuristics -> {root_lp,
sepa_round, root_done, node}_heuristics`. No `try`/`catch` at any level;
`run_heuristics` is a bare switch; the handlers still do throwing work
(`build_models`, `ensure_padm_problem`, `build_polish`, allocations). Three
things were worse than the original finding: reach grew from one call point to
four; the call site armed `data_in.user_solution_certifier(_data)` before the
call and nulled them after, so a throw leaked an armed certifier into every
later callback and lost `user_solution_cb_time_`; and `root_lp_heuristics` set
`r_.heur_root_done_ = true` BEFORE `root_portfolio_pass`, so one throw latched
the root portfolio (and, through the gate in `sepa_round_heuristics`, the
per-round lane) off for the rest of the solve.

Fixed in three places:

- `HeurHookAdapter::runHeuristics` wraps `run_heuristics` in
  `catch (const std::exception&)` + `catch (...)`, logging to `std::cerr`.
  `data_in.user_has_solution` is deliberately NOT cleared, so a point armed by
  an earlier producer is not discarded because a LATER producer failed. This
  is safe because the CONSUMER certifies: `queryExternalSolution`'s tail runs
  `if (!certifyUserSolution(data_in.user_solution)) return;` before
  `addIncumbent`, so a half-written vector from a producer that threw
  mid-`setSolution` is rejected there. It is NOT safe on the grounds that the
  point "was certified before arming" — `HighsCallbackInput::setSolution` sets
  the flag unconditionally and carries no verdict. Anyone tempted to skip
  certification on the strength of this flag should not.
- `queryExternalSolution` restores the certifier pointers and charges
  `user_solution_cb_time_` / `user_solution_cb_node_time_` from a
  `CallbackInvocationScope` destructor, scoped tightly around the invocation so
  the charging boundary is unchanged. This still matters after the adapter
  catch, because the `else` branch is `callbackAction` — arbitrary EXTERNAL
  user code with no catch between it and the search.
- The `heur_root_done_` latch moved to AFTER `root_portfolio_pass` in both
  handlers that run it. Rationale: on the success path the pass always returns
  before any later call point can observe the latch, so behaviour is
  unchanged; on a failed pass the latch stays clear and `root_done_heuristics`
  gets exactly one more attempt from the cut-strengthened end-of-root vertex.
  The retry is bounded — both call points fire at most once per root.

Verified the catch actually catches: a temporary `throw` at the top of
`run_heuristics` (env-gated, removed before commit) fired at all four call
points on `2AP05-13`; the solve completed `Optimal`, obj `-74`, 853 nodes
(vs 852 with the heuristics working) instead of unwinding.

MEASURED EFFECT: none on the healthy path — ctest 207/207 and all eight
reference instances byte-identical in nodes and objective. This is a
robustness fix; it is inert unless a heuristic actually throws.

### 4.2 FIXED 2026-09-09 · MEDIUM · greedy packages primal and dual from different vertices
`highs/bilevel/core/bilevel_greedy.hpp` — `run`, `extract_duals`

`extract_duals` re-solves the follower LP at `best_leader` and reads duals from
THAT solve, while `best_primal_`'s follower block came from an earlier one. On
a degenerate follower the warm re-solve can land on a different optimal vertex,
so complementarity fails and the candidate is rejected for no reason.

`extract_duals` now hands the CERTIFYING solve's own follower vector and
upper-level objective back through out-parameters; `run` ships those instead of
`best_foll` / `best_F`, so primal, dual and objective all come from ONE vertex.
The improvement test is re-applied to the point actually being shipped rather
than to the one that was measured — a different vertex can carry a different
upper-level objective, and the earlier test judged the other one.

MEASURED: INERT. An instrument comparing the two follower vectors (removed
before commit) fired on all 50 greedy candidates produced across 62 curated
instances at TL 60: `moved=0` every time — the warm re-solve landed on the
SAME vertex in every case — and the improvement test still held in all 50. The
degeneracy the entry describes is real in principle and did not occur once
here. Reference set and 62-instance sample unchanged.

### 4.3 FIXED 2026-09-09 · MEDIUM · greedy dual sign-guess is self-defeating
`highs/bilevel/core/kkt_heuristics.hpp` — `greedy_candidate`

Negated the whole dual vector and kept whichever sign gave the smaller
strong-duality residual. Self-defeating three times over: it can only fire when
the duals are NOT SD-consistent (exactly the candidate the repair LP exists to
rescue); `extract_duals` builds `λ >= 0` BY CONSTRUCTION (bound duals through
`max(0, ±rc)`, row duals as `−y_H` for the `<=`-normalised follower rows), so
negating a vector with any strictly positive entry produces one that violates
the KKT model's `λ >= 0` columns and is rejected at the user-solution gate; and
the negation undoes the C1.d aggregation `extract_duals` deliberately applied.

Deleted. The now-unused private helper `strong_duality_residual` went with it —
resolving this sign convention was its only remaining caller.

MEASURED: the guess was DEAD CODE carrying a live hazard. Across 62 curated
instances at TL 60, over all 50 greedy candidates: the flip fired 0 times, and
every one of the 50 dual vectors had a strictly positive entry — so had it
fired, the flipped vector would have been inadmissible in all 50. Removing it
is therefore behaviourally inert and closes the hazard. Reference set and
62-instance sample unchanged.

### 4.4 FIXED 2026-09-09 · MEDIUM · FJ ignores the seed it is given
`highs/bilevel/core/bilevel_fj.hpp` — `run`

`run` started every walk from `best_full_` — a MEMBER persisting across calls —
whenever non-empty, so from the second call on the passed `seed` only primed
`sigmas_`. The node burst never started from the published node LP point it is
documented to seed from, and the dedup key it inserted named a point the walk
never visited.

The FIRST walk of each run now starts at `seed` when the caller supplied one.
Later restarts WITHIN the same run still resume from the run's best: that is
where the armed cutoff has traction, and it is the behaviour the restart loop
was written for.

REACH: this only affects `-j >= 2` or `HBS_FJ=1`. FJ is OFF in the default
single-threaded configuration — every log in the 62-instance sample carries
`[fj] node bursts off by default (HBS_FJ=1 enables them; root FJ is separately
disabled at -j 1 regardless)` — so the default-path measurements cannot see
this change at all, and neither can the reference set.

MEASURED: INERT everywhere I could reach it. A/B on `2AP05-13`,
`general20-30-20-20-20-8`, `general30-30-30-20-20-9`, `lseu-0.900000` at
`-j 4 HBS_FJ=1 -t 300` (with the hunk stashed and rebuilt for the B arm) gave
identical node counts and objectives on all four: 354 / 4177 / 516 / 675679.
The reason is mechanical — on every FJ-enabled instance I tried (those four
plus `interdiction45-3`, `mushroom-best_0_100`, `ex9_0_100`, `sing326_50_50`
under `HBS_FJ_DEBUG=1`) `run()` is invoked exactly ONCE per solve, so
`best_full_` is empty at entry and the two branches coincide. The defect needs
a SECOND call — a node-burst cadence firing after an earlier FJ run certified
a point — which none of these produced. The fix is correct against the
documented contract; it has no measured effect.

### 4.5 FIXED 2026-09-09 · MEDIUM · rounding discards every status
`highs/bilevel/core/bilevel_rounding.hpp` — `restore_bounds`, `run`,
`polish_solve`

Every `changeColBounds`/`changeRowBounds`/`setOptionValue` return was dropped.
`restore_bounds()` is the only thing keeping the shared `polish_` model
re-runnable across fires; a silently failed restore leaves it fixed on a stale
sigma for every later fire — not a wrong answer (the certifier still gates each
candidate) but a silent, permanent loss of the heuristic.

`restore_bounds()` now returns whether every change took. On failure it sets
`polish_stale_`, which makes the NEXT `run()` rebuild the model from scratch —
deliberately not resetting `polish_` in place, because it is still in use by
the caller at every call site. Within the failing fire, `run()` returns
immediately rather than letting attempt 2/3 decode on top of attempt 1's
leftover fixings. `polish_solve` declines to solve when the time limit is
rejected, since a rejected `setOptionValue` leaves the PREVIOUS limit in force
and a shared, long-lived `polish_` could then run to someone else's budget.

MEASURED: INERT, and expected to be — none of these calls is reachable-failing
today. `col_orig_`/`row_orig_` hold the model's ORIGINAL bounds so
`lo <= hi` always and the indices are in range; `remaining()` floors at 0.05s
so the time limit is never out of range. This is a fail-safe, not a bug fix
with a reproducer. Reference set and 62-instance sample unchanged.

---

## 5. Vanilla-path, tooling and build defects

**The old title was "Vanilla-path and build items (upstream mergeability)", and
it was wrong.** It made the whole section read as work that only matters if this
fork is ever merged upstream — which the owner has confirmed it never will be —
and that is why it sat untouched for weeks. On re-reading, 7 of the 10 entries
are defects that bite THIS fork regardless of upstream:

* 5.7 is a soundness bug (index annotations not remapped through a deletion),
  mis-filed as hygiene.
* 5.9 was a tooling failure: the 434-instance benchmark harness could not tell a
  solve from a crash.
* 5.1, 5.2 and 5.6 are ungated behaviour changes to code the fork's own solver
  runs constantly; 5.1's gate is what surfaced the `HighsLambdaCleanup` LP as a
  third repeated-re-solve site nobody had listed.
* 5.8 accepted malformed instances as a *different problem*, silently.
* 5.10 meant two build directories were never ignored.

Only 5.3 (`-fno-semantic-interposition`) and 5.4 (bilevel sources always in
`libhighs`) are genuinely upstream-only, and both are deliberate here. 5.5 is
real locally but is the owner's call, so it is analysed and not changed.

Worked 2026-09-09 on branch `vanilla-path-fixes`. `ctest` 209/209 (207 + the two
new `.aux` rejection tests); `adlittle.mps` 87 simplex iterations /
2.2549496316e+05 on every commit; the eight `-r lp-lp` reference instances and
`K5040W06.KNP -r mip-lp` unchanged in objective AND node count throughout.

### 5.1 FIXED 2026-09-09 · HIGH · per-LP density initialisation, ungated
`highs/simplex/HEkkControl.cpp:30` (verified 2026-09)

`densities_initialised` makes the nine FTRAN/BTRAN/PRICE density estimates
initialise once per LP rather than per solve, for every HiGHS user. Changes the
hyper-sparse vs dense kernel choice on any second solve of one `Highs` object.
Same treatment as the frozen random vectors: gate it on an option.

**Premise corrections.** (a) Ten fields, not nine: nine densities are zeroed and
`dual_col_density` is set to 1. (b) "Changes the kernel choice on any second
solve" is too strong. Measured with a probe that solves one `Highs` nine times
under small cost perturbations (presolve off, all Optimal, identical final
objective): `adlittle`, `shell` and `stair` are iteration-identical across all
nine with the flag either way; `greenbea` first diverges at solve **3** and ends
at 6897 iterations re-initialising vs 7004 carrying. So the divergence is real
and vanilla-visible, but model-dependent and not necessarily at solve 2.

**Fix.** New `simplex_carry_densities` option, default FALSE (= upstream
per-solve re-initialisation), exactly mirroring `simplex_freeze_random_vectors`.
Opted in at the three sites that re-solve one `Highs` object: `hgs_init` (the
single chokepoint for every Highs the bilevel layer builds — KKT model, PADM
1st/2nd, greedy follower, rounding polish, instance loader), `HighsLpRelaxation`
(node LP), `HighsLambdaCleanup` (worker LP). One-shot objects
(`HighsSdRootAggregate`'s probe/EF/append helpers, the repair LP) are
deliberately NOT opted in: a first solve initialises the densities either way,
so opting them in would be noise, not coverage.

**Verification.** Flipping the option's default back to `true` reproduces the
pre-change reference set exactly (node counts 19706 / 852 / 20471 / 1122 / 509 /
3053 / 773 / 100 / 1), which is what proves the gate is equivalent to the old
unconditional code. With the default OFF and the three opt-ins, the shipped
binary reproduces the same set exactly. `ctest` 207/207; `adlittle.mps` 87
iterations / 2.2549496316e+05. `-r mip-lp`: `K5040W06.KNP` 2652 / 1122 nodes
(twice, unchanged, and it restarts); `general20-20-10-20-20-4` primal
99809.4539437 unchanged, nodes in the known spread.

**Two intermediate results that were confounds, recorded so they are not
re-derived.** (1) With only `hgs_init` + `HighsLpRelaxation` opted in, three
lp-lp instances moved (2AP05-1 19706→20261, 2AP05-13 852→780, lseu 20471→20015).
The single missing site was `HighsLambdaCleanup`'s worker LP; adding it restored
every count. (2) `biella1_0_100` appeared to go 4.42s → 8.25s → 5.83s across
those steps. It did not: those runs were eight instances in parallel against
~25 concurrent solver processes from other sessions. A/B'd properly — ONE binary,
serially, carry-all forced by a temporary env override so there is no binary
layout difference either — biella is 4.34/4.33/4.35s vs 4.35/4.34/4.33s, and
the whole lp-lp set is time- and node-identical. **Wall-clock timings from the
parallel reference harness are not usable for a per-solve cost question.**

### 5.2 FIXED 2026-09-09 · HIGH · `HBS_DSE_CARRY` allocates into every returned basis
`highs/simplex/HEkk.cpp:1395, 1646` (verified 2026-09)

Default ON. `getHighsBasis()` allocates and fills an O(n+m) scattered
DSE-weight vector on EVERY basis copy-out, for a feature only the MIP node path
consumes — and every `HighsBasis` a user holds grows by ~8(n+m) bytes. The
in-code comment acknowledges it is "the one unconditional new cost on the
vanilla one-shot LP path".

**Claim confirmed, with one refinement.** The scatter is additionally gated on
`status_.has_dual_steepest_edge_weights`, so "every copy-out" is not literally
true — but on a plain dual-simplex LP solve it does fire. Measured before the
fix, presolve off: `getBasis().scattered_dual_edge_weight.size()` came back
**153 / 2392 / 7797** on adlittle / 25fv47 / greenbea (n+m = 153 / 2392 / 7797,
i.e. the full vector every time); after the fix, 0. With presolve ON the user's
basis comes from postsolve and never showed the growth — but the allocation was
still paid inside `HApp`, on the presolved LP.

**Fix.** New `simplex_carry_dse_weights` option, default FALSE, read by one
accessor `HEkk::dseCarryEnabled()` that both the producer (`getHighsBasis`) and
the consumer (`restoreDualEdgeWeights`) use, so the two sides cannot disagree.
Opted in at the same three sites as 5.1. `HBS_DSE_CARRY=0` is kept as a
process-wide force-OFF for A/B runs; it can no longer force it on.

**Verification.** Shipped configuration reproduces the baseline node counts
exactly on all eight `-r lp-lp` references (19706 / 852 / 509 / 20471 / 3053 /
773 / 100 / 1, run serially, single binary). The instrument is not vacuous:
the same binary with `HBS_DSE_CARRY=0` — carry off everywhere, including the
opt-in sites — moves five of them (19464 / 536 / 19615 / 2481 / 831), so if an
opt-in had failed to take effect the shipped column would have matched that one.
`ctest` 207/207; `adlittle.mps` 87 iterations / 2.2549496316e+05. `-r mip-lp`:
`K5040W06.KNP` 2652 / 1122 nodes twice; `general20-20-10-20-20-4` primal
99809.4539437, nodes in the known spread.

**Bug found while verifying, NOT fixed (out of scope, pre-existing).**
`biella1_0_100 -r lp-lp` prints `Status Optimal` and then HiGHS's own final
check emits `MIP solver claims optimality, but with num/max/sum
primal(1/3.8147e-06/3.8147e-06) infeasibilities` and sets the model status to
Solve error — so under 5.9 it now exits 4. This is **not** caused by 5.1/5.2:
the pre-change baseline log carries the same ERROR, and a control build with
`simplex_carry_dse_weights` defaulted back to `true` reproduces it 3/3. It is
load-dependent — 6/6 serially, but absent from several of the runs made with
eight instances in parallel — which points at a timing-sensitive root
heuristic. Worth its own entry.

### 5.3 OUT OF SCOPE 2026-09-09 (upstream-only, deliberate) · MEDIUM · `-fno-semantic-interposition` on all UNIX builds
`highs/CMakeLists.txt:224` (verified 2026-09)

Changes documented ELF semantics for `libhighs.so` (no `LD_PRELOAD`
interposition of HiGHS symbols) for every downstream consumer and packager.
Should be an option defaulting OFF.

**Not done.** It only affects downstream packagers and `LD_PRELOAD` users, of
which this fork has none, and it is there for speed. Left as is.

### 5.4 OUT OF SCOPE 2026-09-09 (upstream-only) · MEDIUM · bilevel sources always compiled into libhighs
`cmake/sources.cmake:376, 399-403`

`BUILD_BILEVEL` gates only the app and the tests. Six bilevel-only MIP sources
are unconditionally in `highs_sources`, and core files include
`bilevel/data/env_flag.hpp` / `bilevel/core/det_effort.hpp`. A vanilla user
compiles, links and ships all of it.

**Not done.** The cost falls entirely on vanilla users of this fork's
`libhighs`, of which there are none. Note the coupling runs the other way too:
core files include `bilevel/data/env_flag.hpp`, and 5.1's measurement harness
used exactly that include from `HEkkControl.cpp`.

### 5.5 ANALYSED 2026-09-09, NOT CHANGED (owner's call) · MEDIUM · ABI growth in installed public headers
`HighsLp`, `HighsBasis`, `HighsOptionsStruct`, `HighsCallbackInput/Output`,
`HEkk` (by value in `Highs`) all grew members. Any object compiled against
upstream 1.15.1 headers and linked to this `libhighs.so` is silently corrupt.
Bump SOVERSION for the fork.

Deliberately left alone: a SOVERSION change rewrites the `.so` name in every
build tree in flight, including other people's right now. What follows is the
evidence and the options.

**The claim is true and the magnitudes are large.** The fork's merge base with
upstream is `04024d701` (the 1.15.1 merge). Compiling one `sizeof` probe twice —
once with `-I` on this tree's headers, once on `git archive 04024d701` — gives,
for the installed public headers (all five files are in `highs_headers`):

| type | upstream 1.15.1 | this fork | delta |
|---|---|---|---|
| `HighsLp` | 1008 | 1320 | +312 |
| `HighsBasis` | 96 | 128 | +32 |
| `HighsOptionsStruct` | 1368 | 1392 | +24 |
| `HighsOptions` | 1400 | 1424 | +24 |
| `HighsCallbackOutput` | 248 | 280 | +32 |
| `HighsCallbackInput` | 40 | 56 | +16 |
| `HighsCallback` | 384 | 440 | +56 |
| `HighsSimplexInfo` | 1040 | 1048 | +8 |
| `HEkk` | 14656 | 17464 | +2808 |
| **`Highs`** | **23176** | **27432** | **+4256** |

`Highs` is the one that bites hardest, because it is what user code holds by
value: a TU compiled against upstream headers reserves 23176 bytes and then
calls this library's constructor, which initialises members out to 27432. That
is a 4 KB overwrite past the end of the object, on the stack in the common case.
`HighsCallbackDataIn` (32) is the only probed type that did not move.

**The `.so` currently gives no warning at all.** `objdump -p` on the built
library reports `SONAME libhighs.so.1` — byte-identical to any upstream 1.x, so
the dynamic linker binds it happily.

**A bump has to be made in two places, and one of them is easy to miss.**
`highs/CMakeLists.txt:42` and `:164` set `SOVERSION 1.15`, but under
`FAST_BUILD=ON` — the documented build for this project — `CMakeLists.txt:880`
pulls in `cmake/cpp-highs.cmake`, whose line 35 sets `SOVERSION
${PROJECT_VERSION_MAJOR}` and **wins**. That is exactly why the SONAME reads
`.so.1` and not `.so.1.15`. Editing only `highs/CMakeLists.txt` would look like
a fix and change nothing under the build everyone uses.

**Options, cheapest first.**

1. **SONAME suffix, no version-number change.** `SOVERSION
   ${PROJECT_VERSION_MAJOR}-bilevel` in `cmake/cpp-highs.cmake` (and the two
   `highs/CMakeLists.txt` sites for the non-FAST_BUILD path) gives
   `libhighs.so.1-bilevel`. An upstream-built consumer then fails to *load*
   instead of corrupting memory, and nothing that builds against this tree cares
   what the file is called — but every in-flight build tree has to relink, and
   any script or RPATH pinning `libhighs.so.1` by name breaks.
2. **Version-number bump** (`Version.txt` → e.g. `HIGHS_MAJOR=2`). Same
   protection, but it also changes `highs.pc`, the CMake package version, the
   Python wheel version and every `find_package(HIGHS 1.15)`. More collateral
   than option 1 for the same benefit.
3. **Namespace the symbols** (an inline namespace around the public types).
   The only option that turns the failure into a *link* error naming the
   symbol, rather than a load error. Much the largest diff; not proportionate.
4. **Do nothing, document it.** Defensible if nobody outside this repo ever
   links `libhighs.so`. The known incidents were both *inside* the repo — a
   colleague's rebuild swapping `libhighs.so` mid-benchmark, and RUNPATH not
   pinning the library — and an SOVERSION bump would not have stopped either,
   since both loaded a fork-built library into fork-built binaries.

**Recommendation: option 1 if it is done at all**, at a moment when no
benchmark is in flight, with `cmake/cpp-highs.cmake` as the primary edit and the
two `highs/CMakeLists.txt` sites kept in sync. Note that it protects against a
scenario (upstream-built consumer, this `.so`) that has not actually happened
here, while the scenario that HAS happened twice — fork-vs-fork `.so` mixing —
is unaffected by it. That is the honest trade-off, and the reason this is the
owner's call and not a mechanical fix.

**Note:** 5.1 and 5.2 in this same round each added a `bool` to
`HighsOptionsStruct`, so the +24 above includes them; the divergence grows every
time the fork adds an option. 5.6 added an `LpAction` enumerator, appended last
specifically so no existing enumerator's value moved.

### 5.6 FIXED 2026-09-09 · MEDIUM · `changeCoeff` can reuse stale DSE weights
`highs/simplex/HEkk.cpp:360-381` vs `highs/lp_data/HighsInterface.cpp:1108`

`updateStatus` excludes `kNewRows` from the `matrix_generation_++` set, but
`changeCoefficientInterface` reuses `kNewRows` for a CHANGED coefficient. After
`Highs::changeCoeff`, `basis_.dse_generation == matrix_generation_` still holds
and `restoreDualEdgeWeights` accepts weights for a different basis matrix.
Degraded pricing, not a wrong answer.

**Confirmed exactly as written**, and confirmed to be **public-API only**:
`Highs::changeCoeff` has no in-tree caller outside the test suite and the C API,
so like 5.7 it does not fire in our own runs.

**Fix.** New `LpAction::kChangedCoefficient`, appended LAST in the enum so no
existing enumerator's value moves. It is handled identically to `kNewRows` in
`updateStatus`'s second switch and joins the generation-bumping set in the
first. `changeCoefficientInterface` now reports it. The `kNewRows` exemption is
an *append* argument — appended rows leave every existing basic variable's
weight untouched — and changing an entry of B is not an append.

**Verification.** New `changeCoeff-bumps-matrix-generation` in
`check/TestAlienBasis.cpp` reads the generation through the one place it is
observable, `getBasis().dse_generation`, with scaling pinned off (`kScale` also
bumps and would make the assertion pass for the wrong reason) and a non-vacuity
`REQUIRE(generation_before >= 0)`. Checked against the bug: reverting the one
call site to `kNewRows` fails it with `0 != 0`. `ctest` 209/209; `adlittle.mps`
87 iterations / 2.2549496316e+05; eight `-r lp-lp` references and both
`-r mip-lp` runs unchanged.

### 5.7 FIXED 2026-09-09 · MEDIUM · delete interfaces do not remap `bilevel_`
`highs/lp_data/HighsInterface.cpp:719, 782`

Neither `deleteColsInterface` nor `deleteRowsInterface` remaps or invalidates
`lp_.bilevel_.pairs`/`row_pairs`, whose entries are indices into that exact LP.
`Highs::deleteCols` after `addComplementarityPair` leaves indices addressing
unrelated columns — the exact failure the annotation struct exists to prevent.

**Premise corrections.** (a) The title said "delete/add"; the ADD side is not a
defect. `addCols`/`addRows` append behind the existing space, so every
registered index keeps its meaning. Only deletion compacts. (b) The defect is
**not reachable from inside this solver**. The only in-tree caller of
`Highs::deleteRows` is `HighsLpRelaxation::removeCuts` on `lpsolver`, and
`HighsLpRelaxation::loadModel` does `lpmodel.bilevel_.clear()` before
`passModel` — deliberately, under the raw-index contract. `Highs::deleteCols`
has no in-tree caller at all outside the QP/LP-modification tests, none of
which register pairs. So this is a **public-API** soundness bug (C API,
highspy, and any embedder combining `addComplementarityPair` with
`deleteCols`), not a live bug in our own runs. Fixed anyway: the composition is
exported, and the guard is exercised by a real test rather than being defensive
dead code.

**Fix.** `buildDeleteIndexMap` reproduces the `updateOutInIndex` compaction that
`deleteBasisEntries` / `HighsLp::delete*FromVectors` apply, giving old→new (or
−1). `deleteBilevelAnnotations` then splits the struct by what dropping costs:

* `pairs` / `row_pairs` are model semantics, so survivors are remapped and a
  pair that loses a member is dropped with a `kError` line saying the model is
  now a relaxation — it cannot be expressed against the LP that remains.
* `sd_capbound` / `sd_template` are derived cut-generation bookkeeping with no
  per-entry survival semantics (both describe partitions of one bilinear block,
  where dropping a single *term* is unsound). Any deletion discards them
  wholesale with a `kWarning`; losing cuts is weaker, never wrong.

Built before the `is_mask_` rewrite at the end of each interface, which
destroys the incoming mask.

**Verification.** New `compl-pair-delete-remap` (interval / set / mask forms,
column and row spaces, member-loss drop, bound metadata carried along). The
instrument was checked against the bug: with the remap body short-circuited the
test fails at the first shifted index (`p[0].first`, 1 == 0), so it is not
vacuous. `ctest` 207/207. Behaviour-neutral: `adlittle.mps` 87 iterations /
2.2549496316e+05, and all eight `-r lp-lp` reference instances plus
`K5040W06.KNP -r mip-lp` bit-identical in objective AND node count.

### 5.8 FIXED 2026-09-09 · MEDIUM · `.aux` parser accepts malformed input
`highs/bilevel/data/aux_file_parser.hpp:189, 230`

`static_cast<Dimension>(std::stoll(...))` with `Dimension = int` truncates
silently; `stoll` accepts trailing garbage (`"12abc"` → 12) with no diagnostic.

**Premise extended — the entry named the two least dangerous sites.** There is a
third, `std::stod(tokens.back())` on the lower-level objective coefficient in
every `@VARSBEGIN` line, with exactly the same trailing-garbage hole. It is the
one that actually reaches the solver: `@NUMVARS`/`@NUMCONSTRS` are cross-checked
against the real name counts at the end of `parse_aux_file`, so a mangled count
is usually (not always) caught downstream, whereas **nothing** cross-checks a
coefficient. `"1.0xyz"` became 1.0 and the solve reported an optimum for a
problem the file does not describe.

**Fix.** Two strict helpers, `parse_dimension` and `parse_real`, both demanding
the whole token be consumed (`std::stoll`/`std::stod` with the `pos`
out-parameter), and `parse_dimension` additionally rejecting negatives and
anything past `numeric_limits<Dimension>::max()` instead of narrowing. All three
call sites go through them.

**Verification.** Four malformed files, each run through the binary: `1abc`,
`4294967297`, `-1` after `@NUMVARS`, and `1.5xyz` as a coefficient — all four
now exit 1 with a specific `AUX_FILE_PARSER` message naming the offending token;
a well-formed control still parses. The instrument was checked against the bug:
rebuilt with the full-consumption test short-circuited, `1abc` and `1.5xyz` were
both accepted and **solved to completion**. Two of the cases are vendored as
`check/bilevel/instances/malformed/` and pinned by ctest with
`PASS_REGULAR_EXPRESSION`, so the assertion is the diagnostic, not merely a
non-zero exit. **ctest is now 209/209** (207 + these two). `adlittle.mps` 87
iterations / 2.2549496316e+05; the eight `-r lp-lp` references and both
`-r mip-lp` runs unchanged.

### 5.9 FIXED 2026-09-09 · MEDIUM · `RunHighsBilevel` always exits 0
`app/RunHighsBilevel.cpp:275, 298`

`solve()` returns void and `main` returns 0 on every non-throwing path, so
optimal / time-limit / infeasible / numeric-failure are indistinguishable to any
script. `MIPSolverExitCode` exists but never reaches the exit status.

**Fix.** `HiGHSBilevelSolver` gains `status()` (plus `incumbent()`,
`best_bound()`, `nodes_explored()`); `main` maps it through `exit_code_of`:
0 optimal, 1 no result (usage / instance / exception), 2 infeasible, 3 time
limit, 4 numeric or any other `MIPSolverExitCode`. 5/6 exist only to keep the
switch exhaustive and are documented as not currently produced —
`run_native_bnb` never assigns `SUBOPTIMAL`, and `INPROGRESS` is always
overwritten. Documented in `--help` and in `docs/solver_options.md`.

**In-repo breakage this change would have caused.** `check/bilevel/ab_compare.py`
overwrote `status` with `"EXIT-%d"` on *any* non-zero return code. Left alone,
every time-limit run would have been relabelled `EXIT-3` on both sides and the
comparison destroyed. Its guard now excludes the outcome codes `{0,2,3,4,5}`
while keeping its original point (a segfault must not parse as "no data").

**Verification** — each outcome produced by actually running the binary and
reading `$?`: `2AP05-13 -r lp-lp` → 0 (Optimal); `general20-20-10-20-20-4
-r mip-lp -t 10` → 3 (Time limit reached); a synthetic instance with
conflicting leader rows → 2 (Infeasible); missing instance / no `-i` /
unknown flag / `-t abc` → 1; `-h` → 0. `ctest` 207/207; `adlittle.mps` 87
iterations / 2.2549496316e+05; all eight `-r lp-lp` references and
`K5040W06.KNP -r mip-lp` unchanged in objective and node count. The only
observable change on the solver path is the exit status itself.

**Noted, not changed:** an instance with no bilevel-feasible point
(`biella1_0_100`) reports `Optimal` with primal bound `1e10` and therefore
exits 0. The exit status alone will not flag that case; it is a report-level
convention, out of scope here.

### 5.10 FIXED 2026-09-09 · LOW · `.gitignore` line is concatenated
`.gitignore:299` (verified 2026-09) — reads `build-latestbuild-fj/`, because the
fork's addition was appended to upstream's newline-less last line. Neither
`build-latest` nor `build-fj/` is ignored.

**Premise confirmed, including the provenance.** `build-latest` came from
upstream (Ivet Galabova, 83d77e43f) with no trailing newline; `d59fc8b8f`
("untrack the build-fj artifact directory") appended `build-fj/` straight onto
it — the diff shows the `\ No newline at end of file` marker on the removed
line. Split into two lines. `git check-ignore` before → only the nonsense path
`build-latestbuild-fj/` matched; after → `build-latest`, `build-latest/x`,
`build-fj/` and `build-fj/x` all match and the nonsense path does not.

---

## 6. MIP data / instrumentation

### 6.1 FIXED 2026-09-09 · HIGH · debug-solution loader has no size check

> **Review found the first version of this fix refused on a PROXY.**
> `activate()` receives four violations from `solutionFeasible` — bound, row,
> integrality, complementarity — and checked only the last. A debug solution
> simply INFEASIBLE for the model still activated, which is verbatim the
> failure this entry exists to prevent. Measured with the repo's own
> `check/instances/flugpl_integer.sol`, which is infeasible for `flugpl.mps`
> (row violation 8600) and used to activate, then emitted a stream of
> `[debugsol] EXCLUDED` lines — soundness alarms with no soundness bug. Now
> refused on ALL FOUR, naming the worst violation and printing all of them.
>
> Also fixed: the coverage gate counted VALUE LINES on the sparse branch while
> computing `num_assigned` and not using it, so a sparse file naming one
> column twice passed with another column silently fabricated as 0 — the
> half-loaded state the gate exists to catch. Both branches now count distinct
> assigned columns.
>
> Trap worth knowing: `HBS_WRITE_MODEL`'s MPS dump renames every column to
> `x0..x144`, so the obvious "dump the KKT model, solve it, feed the solution
> back" workflow produces a file that misses on 120 of 145 names and is
> correctly refused. That refusal is the guard working, not a bug. The KKT
> model itself names all its columns.

`highs/mip/HighsDebugSol.cpp`, `activate()`

`nametoidx` was built from `orig_model_->col_names_` with no size check (OOB read
when names are absent). If every lookup missed, `debugOrigSolution` stayed
all-zero, which trivially satisfies complementarity, passed the activation gate,
printed "debug sol active", and ran the whole facility against the zero vector.

BOTH halves measured, both real.

*All-zero acceptance* — `highs-bilevel`, `-r lp-lp`, 2AP05-13, `-DDEBUGSOL=ON`,
a solution file naming columns the model does not have: **0 of 145 names
matched**, `|x|_1 = 0`, `debug sol active` printed. The run then died on
`registerDomain`'s row-bound assert — a soundness ABORT produced by the
instrument itself, indistinguishable from a real one. Same on `-r mip-lp`
(`activate()` runs before any mode-specific code, so the mode cannot matter).

*OOB read* — needs a model with no column names. Neither shipped binary
produces one (`highs` gets names from the MPS reader; the bilevel model builder
calls `passColName` — measured `col_names = 145` for the KKT model of
2AP05-13, which refutes the "the KKT model has no names" guess). Reachable
through the library API: a 3-column MIP passed with `Highs::passModel` and no
names reports `num_col = 3, col_names = 0` inside `activate()`, i.e. three
reads past the end of an empty vector. `Highs::clearModelNames()` is public and
gets there too.

FIX: refuse activation, loudly, in three cases — `col_names_.size() !=
num_col_`; any value line in the file naming no column; and a *dense* file
(`# Columns N`, `N >= 0`) that does not assign every column. Sparse files
(`# Columns -k`) still load, since absence there IS the value. Every refusal
path now clears `debugOrigSolution` / `debugSolution` / `debugSolRowActivity`
and resets `debugSolObjective` — including the pre-existing complementarity
refusal, which used to leave a loaded-but-inactive solution for `shrink()` to
keep remapping.

Also added `HBS_DEBUGSOL_FILE` (HIGHS_DEBUGSOL builds only, never overriding
the option): `mip_debug_solution_file` is a HiGHS option and `RunHighsBilevel`
has no plumbing for it, so the fork's primary soundness instrument could not be
switched on from the fork's own binary at all.

Verified: `ctest` 207/207; all eight reference instances bit-identical in nodes
and objective (`-r lp-lp`); `highs` + a correct solution file on flugpl / gt2 /
egout / rgn / dcmulti / lseu still activates and runs (444 live conflict checks
across them), and the bogus-file runs above now print the refusal instead of
aborting.

### 6.2 REFUTED 2026-09-09 · was HIGH · `checkStoredConflict` silently skips the worst case
`highs/mip/HighsDebugSol.cpp`, `checkStoredConflict`

The reasoning is sound — a skipped entry makes `numSatisfied < len`
unfalsifiable, so the clause is waved through — but neither skip is reachable,
so an assert would sit on a path no call site can produce.

`isRow` is impossible **statically**: the only two callers are
`HighsConflictPool::addConflictCut` (returns before writing anything when
`conflictHasRowEntry(reasonSideFrontier)`) and `addReconvergenceCut` (same,
plus `reconvergenceDomchg.isRow`). The entries handed to this function are
exactly those frontier members, and entry 0 of a reconvergence clause is
`flip(head)`, whose three-member aggregate initialisation leaves `isRow`
false. The pool-level filter is unconditional and sits *above* this call.

MEASURED (stock MIPs through `highs`, `-DDEBUGSOL=ON`, correct solution files;
counting restricted to calls where `debugSolActive` — the first pass counted
inactive calls too and reported thousands of "out-of-range columns" that the
function's own early return had already made irrelevant, which is the trap this
entry is a good example of):

| instance | live checks | entries | isRow | col out of range | checks with any skip |
|---|---|---|---|---|---|
| flugpl | 266 | 857 | 0 | 0 | 0 |
| bell5 | 144 | 907 | 0 | 0 | 0 |
| dcmulti | 28 | 124 | 0 | 0 | 0 |
| lseu | 4 | 115 | 0 | 0 | 0 |
| gt2 | 1 | 19 | 0 | 0 | 0 |
| egout | 1 | 13 | 0 | 0 | 0 |

`debugSolution.size() == numCol()` at all 444. `highs-bilevel` reaches this
function **zero** times on 2AP05-13 and general20-20-10-20-20-4 in BOTH
`-r lp-lp` and `-r mip-lp` (conflict analysis bails out on pair models), so
stock MIPs are the entire live population — and there `isRow` cannot exist at
all, no row pairs being present. No code change; the proof is recorded in the
comment at the skip so it does not get "fixed" later.

### 6.3 REFUTED 2026-09-09 (premise MOOT) · was MEDIUM · `hasSdTemplate` reads the wrong model

> **Review correction 2026-09-09: the "0 divergences" measurement is FALSE and
> is retracted.** The boolean does diverge, on `K5040W06.KNP` under
> `-r mip-lp`: the instance restarts, the restart's `remapSdTemplate` reports
> `all 40 link(s) vanished under presolve (0 zero, 40 folded)`, and the
> presolved template is then empty while `orig_model_` still carries 40 links.
> Reproduced independently. It is mode- AND restart-dependent — 15 of 24
> sampled `mip-lp` runs restart, 0 of the `lp-lp` runs do — so a sweep that
> never reaches a restart sees nothing. This is the same single-mode
> measurement failure that produced the wrong refutation of 1.3.
>
> The verdict "no code change" still stands, but on a different basis: the
> consequence is COST ONLY (extra root separation rounds plus the raised stall
> allowance on a restart with no template left to serve), never a wrong
> answer. Note the entry's original closing argument — that switching the read
> would cost root rounds with no measurement to justify it — now has a
> counter-case in which the CURRENT read costs them.

`highs/mip/HighsMipSolverData.cpp` (`hasSdTemplate`, `evaluateRootNode`)

"The separator it serves reads the PRESOLVED template" — that separator no
longer exists. `separators` (`HighsSeparation.cpp:108-121`) holds tableau /
path / mod-k / `HighsComplementarityCuts` / `HighsSdCapBoundCuts`; the latter
reads `sd_capbound`, not `sd_template`. The only remaining `sd_template`
consumer in the MIP core is `addSdRootAggregateModelRows`, which appends
permanent model ROWS from inside `finalizeRootModel` — before
`evaluateRootNode` runs at all. So `hasSdTemplate` is not a gate in front of a
template consumer any more; it is a plain "take root separation rounds on
SD-template instances" knob, and the argument that it must therefore read the
presolved template does not follow.

The index spaces genuinely differ in COUNT — `remapSdTemplate` drops links and
can clear the presolved copy outright — but the BOOLEAN this gate computes
never diverged.

MEASURED, ~90 root evaluations over 40 curated instances × {`-r lp-lp`,
`-r mip-lp`}: **0 divergences**. Counts differ freely (`orig=320 solving=59`,
`orig=415 solving=360`, `orig=84 solving=20`, …) but `solving` was never
empty while `orig` was non-empty, and the `[sd-root-agg] template DISABLED by
presolve` path never fired.

No behaviour change: switching the read would cost root rounds on any instance
where presolve clears the template, with no consumer to justify it and no
measurement of the cost. The stale comment claiming a separator reads this has
been replaced with the above.

### 6.4 DEFENSIVE ORDERING 2026-09-09 (not a bug fix) · MEDIUM · `performRestart` does not stop the background probe
`highs/mip/HighsMipSolverData.cpp`, `performRestart`

Mutates `presolvedModel`, `postSolveStack`, `complroot*` and the domain while
the side-probe thread reads exactly those — `mipsolver.model_` points at
`presolvedModel`, and `probePass` reads `bilevel_.pairs` through it for the
whole sweep. The entry's "safe today because the callers stop it first" was
CHECKED, not assumed, and holds:

* `HighsMipSolver.cpp`'s `performRestart` lambda calls `stopBackgroundProbe()`
  on the line before, and the only `goto restart` does too.
* `performRootRestart` runs inside `evaluateRootNode` ⊂ `runRootRestartPhase`,
  which completes before the single `startBackgroundProbe()` call site.

MEASURED with an instrument printing `bgprobe_active_` at every
`performRestart` entry: **0 at all 9 restarts** over 4 curated instances in
`-r mip-lp -j 8`. The necessary control — otherwise the reading is vacuous —
is that the probe was genuinely alive in that configuration:
`general30-30-30-20-20-9` spawned it 3 times against 3 restarts. `-r lp-lp -j 8`
restarts **zero** times on those instances, so `mip-lp` is the only mode in
which this is observable at all.

`stopBackgroundProbe()` is now the first statement. It returns immediately when
`!bgprobe_active_`, so it is a no-op on both paths; the point is to make the
ordering a property of the function rather than of its callers. Not a fix, and
this entry should not be read as one.

### 6.5 REFUTED 2026-09-09 · was MEDIUM · `hasViolatedComplementarityPair` lacks the size guard
`highs/mip/HighsMipSolverData.cpp` (`hasViolatedComplementarityPair`),
`highs/mip/HighsMipSolver.cpp` (original-space pair verification)

Both halves are on paths that cannot be reached, so per the section rule
nothing was written; only the reasoning is recorded at the code.

**The `col_value` size guard.** MEASURED over ~87 000 live calls on 4 curated
instances × {`-r lp-lp`, `-r mip-lp`} (2AP05-1, lseu-0.900000,
general20-30-20-20-20-8, general30-30-30-20-20-9 — 31 500 / 25 500 / 8 500 /
20 000 calls in `mip-lp`, far fewer in `lp-lp`), plus a 40-instance sweep:

| quantity | count |
|---|---|
| calls with `col_value` empty | 0 |
| calls with `col_value.size() != num_col_` | 0 |
| pair index out of range | 0 |
| pair index negative | 0 |
| calls with LP model status != `kOptimal` | 0 |
| calls with `row_value.size() != num_row_` | 0 |

The last row matters as much as the others: the *precedent* this entry cites —
"the row-pair loop two lines below does guard" — is itself inert, so it is not
evidence that the column loop needs one. The status row explains the whole
table: all four call sites sit behind `scaledOptimal()` or immediately after a
separation round that preserves it, so the function only ever sees a solved LP.

**The `< 0` guards.** Unreachable by construction, not just unobserved.
`Highs::addComplementarityPair` and `Highs::addComplementarityRowPair` reject
`s_col/row/lam_col < 0` at the API boundary and are the ONLY writers of
`orig_model_->bilevel_`; `remapComplementarityPairs` pushes the presolved
copies only under `ps >= 0 && pl >= 0`. The `-1` in the pair structs comes from
their default constructor, which no producer uses.

Residual, stated so a future reviewer knows where to look rather than
re-deriving it: `hasViolatedComplementarityPairs()` (the wrapper) has no
`scaledOptimal` guard of its own, and its caller at the SD template-only
round-exit does not re-check the status. That is the one call site whose
precondition is inherited rather than local; it never produced a non-optimal
LP in any run above.

### 6.6 FIXED 2026-09-09 · LOW · `std::printf` to stdout from libhighs
`highs/mip/HighsSdRootAggregate.cpp` (9 sites), `highs/mip/HighsMipSolverData.cpp`
(3 sites), `highs/mip/HighsMipSolver.cpp` (`reportSolveDiagnostics`, the
`[worker-profile]` block)

Rerouted through `highsLogUser(..., HighsLogType::kInfo, ...)`. kInfo carries no
prefix (`HighsIO.cpp:123`), so the bytes on stdout are unchanged for the default
`output_flag = true` runs the benchmark tooling greps.

WHICH SITES: only the ones with no `HBS_*` gate, i.e. the ones that fire on the
default path — the SD root block is unconditional. The three
`HBS_SD_ROOT_AGG_DEBUG` dumps in `HighsSdRootAggregate.cpp`, the
`HBS_SD_ROOT_AGG_DEBUG` block in `runSetup`, the `complRedcostLog()`-gated
`[compl-probe]` / `[compl-redcost]` prints and the `HBS_NODE_PROFILE`
`[node-profile]` block deliberately KEEP `std::printf` / `std::cout`: they are
opt-in diagnostics that are wanted regardless of log settings, and this
project's tooling consumes them. Two file-local helpers
(`sdAggregateBlock`, `deriveSdBlockAndCorners`) and
`SdTemplateRemapper::report` gained a `const HighsLogOptions&` parameter; that
is the whole structural cost.

Verified:
* `ctest` 207/207; all eight reference instances bit-identical in nodes and
  objective (`-r lp-lp`).
* Text preserved: the `[sd-root-agg]` lines of all eight runs are byte-identical
  to the pre-change runs once wall-clock/iteration fields are masked (5 lines
  each on seven of them, 3 on xuLarge1000-1).
* Routing actually respects `log_options`, which is the point and is NOT
  observable from the default-on runs above: `highs --parallel on --threads 8`
  on bell5 with `log_to_console = false` and `log_file = …` now puts
  `[worker-profile]` in the LOG FILE and **not** on stdout (`0` occurrences on
  stdout, `1` in the file). `std::cout` could only ever have done the opposite.

Not demonstrated, and stated rather than glossed: no `output_flag = false` run
that reaches the `[sd-root-agg]` sites was constructed. `RunHighsBilevel` forces
`output = true` for the main model (`kkt_reformulation.hpp`, `configure`), and
`addSdRootAggregateModelRows` returns 0 for sub-MIPs, so there is no path to it
from either shipped binary. The suppression itself is a property of
`highsLogUser` (`HighsIO.cpp:107`, `if (!*log_options_.output_flag) return;`),
not of these call sites, and the log-file test above exercises the same call.

NOTED, not acted on (outside this section): `getMaxNumWorkers()` returns 1
unless `options_mip_->parallel == "on"`, and nothing in the bilevel driver ever
sets that option — `-j 8` sets `threads` only. So parallel TREE search never
engages from `highs-bilevel` ("Using 1 max workers. Parallel search off" in
every `-j 8` run here), and `[worker-profile]` is dead on that path. The
background side-probe is separate and does start at `-j >= 2`.

---

## 7. Refactoring (structural, no behaviour change)

Four of the six original targets were done on branch `refactor`
(`remapSdTemplate` 741→63, `separateLpSolution` 930→282, `evaluateRootNode`
655→425, `cleanupSolve` 451→89). Remaining:

- **PARTLY DONE 2026-09-09** `HighsMipSolver::run`. The sizes here were stale:
  at the start of this pass it was **1254** lines with **28** lambdas, not
  1201/15 — the `heuristics-rework` merge grew it.
  `applyBackgroundProbeResults(mipdata, options)` is now lifted out (1254 →
  **1191**), as a file-static free function rather than a member: a member
  would grow `highs/mip/HighsMipSolver.h`, which is in `highs_headers` and so
  installed (finding 5.5). It needed nothing from `HighsMipSolver` but
  `mipdata_` and `options_mip_`, and `HighsMipSolverData` is a struct.
  **DONE 2026-09-22**: `HighsTreeSearchDriver` (`highs/mip/HighsTreeSearchDriver.{h,cpp}`) now holds the whole tree search; `run()` constructs it. Byte-identical nodes/LP iterations on kp500, enigma, 2AP05-1 for the serial and barrier loops.
- **DONE 2026-09-21 (both seams, scoped by measurement)** — branch
  `kkt-restructure`. `slater_dual_bounds.hpp` (743 lines): the whole
  HBS_SLATER pipeline as free functions over `slater::Inputs` — the caveat's
  predicted design cost turned out small because the block's REAL member
  surface was only {model_, data_, first_dual_var_idx_, slater_budget_}
  (the other underscore hits were column-name string prefixes); the class
  keeps a 12-line forwarder owning the ensure_c_rows/build_d_rows cache
  contracts, and slater_budget_ died as a member. `sd_exact_row.hpp` (277):
  only the PURE leaves moved — leader_binarization_certified (surface:
  model_+data_, consensus passed by const ref; public forwarder kept for
  solver.hpp's banner) and SdRowSpec/build_sd_row_spec (data_ only). The
  entry's old ~540 estimate for this seam included add_exact_sd_row and the
  mode plumbing, which have since grown stateful couplings (lambda oracle,
  capbound links, u_sd/link maps, both presolve objects) and stay on the
  class — extracting them needs an SdExactState design, not a file move.
  setup_root_heuristics was also re-split (the version dropped at the
  cleanup-stack rebase, re-derived on the trunk). kkt_reformulation.hpp:
  3637 → 2792 lines. Still >150 lines inside the class:
  configure_root_heuristic_engines (~247, mostly the measured coupling-gate
  narrative), screen_sd_gate (~238), and the b_of_vector..configure tail
  region the span metric overstates. ctest 51/51; cert coverage =
  TestSdCertRefusal + both TestSdBruteForce arms.
- **PREMISE GONE 2026-09-09** `highs/bilevel/core/kkt_heuristics.hpp` — the
  named target no longer exists. `heuristics_callback` was decomposed by the
  `heuristics-rework` merge into a `run_heuristics` dispatcher plus per-phase
  methods (`root_lp_heuristics`, `root_done_heuristics`,
  `sepa_round_heuristics`, `root_portfolio_pass`, `node_heuristics`,
  `node_heur_scaffold`), and it survives only in doc references. The file is
  now **2484** lines; the largest remaining functions are
  `root_portfolio_pass` (~418) and `padm_run_root` (~355). Neither is at six
  nesting levels. Re-argue this entry against those two before acting on it —
  the ~370-line six-level function the entry was written about is gone.
- **PARTLY DONE 2026-09-09** Missing shared abstractions.

  **The `refuseUnderComplementarity` premise was WRONG and is corrected here.**
  The entry claimed one gate "copy-pasted at ~30 sites". `HPresolve.cpp` has 25
  `isComplRow` references, and they are not one pattern:

  | shape | count | note |
  |---|---|---|
  | plain skip / early return | most | differing control flow (`continue`, `return`, `return Result::kOk`), not interchangeable |
  | composite conditions | several | e.g. `!isComplRow(row) && (isEquation(row) \|\| !hasComplementarity())` |
  | not a guard at all | 2 | hashing (`hashMix`) and a statistics counter |
  | **pinned-dual variant** | **2** | the subtle one |

  A single mechanical extraction over all 25 would have been worse than the
  status quo — it would have flattened genuinely different control flow behind
  one name.

  What WAS extracted is the variant that is subtle, duplicated, and
  demonstrably easy to miss: `HPresolve::complDeletionRelaxesModel(row)`,

  ```cpp
  isComplRow(row) && !(rowComplDual[row] >= 0 &&
                       model->col_upper_[rowComplDual[row]] <= primal_feastol)
  ```

  It is NOT interchangeable with a plain `isComplRow` skip — it still permits
  deletion once the dual is pinned at 0, which is what keeps ordinary
  redundant-row removal working on solved pairs. Both users
  (`checkRowRedundant` and the `finaliseProbing` removal added for 1.3) now
  call it, so "which row-deleting paths are guarded?" is one grep. 1.3 was a
  row-deleting path that had NEITHER test.

  **`HeurBudget` — DONE 2026-09-09** (`8e01c08a1`), as
  `KktReformulation::bnb_time_left(d)` and
  `KktReformulation::heur_budget(cap, floor, d)`, twelve sites routed.
  Premise corrected on the way: the shared expression
  `bnb_time_limit - heur_clock(d)` occurs at **twelve** sites, not seven; the
  full `max(floor, min(cap, left))` shape occurs at seven of them, so that
  count was right, but it is **not verbatim** — the floor is 1s at six sites
  and 0.5s at `fj_time_cap`. Folding the floor into the helper as a constant
  would have silently doubled `fj_time_cap`'s floor. The other five sites take
  `bnb_time_left` only (two nest an extra per-engine-pool `min` under a 0.1s
  floor, two subtract a locally measured elapsed, one has no floor at all).

  **`EffortClock` — DONE 2026-09-09** (`1f853c2c7`), as
  `core::effort_secs(ticks_since_start, wall_start)` in `det_effort.hpp`,
  three sites routed. Premise corrected: it is **seven** files, not four
  (`kkt_reformulation`, `kkt_heuristics`, `bilevel_fj`, `bilevel_rounding`,
  `padm_heuristic`, `HighsMipSolver.cpp`, `HighsMipSolverData.cpp`) — and,
  decisively, they are **six different clocks**, not one:

  | shape | sites | why it cannot share |
  |---|---|---|
  | ticks-delta vs `steady_clock` wall | 3 | — **extracted** |
  | charge the nominal CAP in det mode, not any measured quantity | 2 | deliberate; commented as such at both |
  | two-term work model with a SECOND calibrated rate (`det_fj_steps_per_sec` + tick rate) | 1 | different unit |
  | threshold COMPARISON against an ABSOLUTE tick count | 1 | not a delta, not seconds |
  | `HighsTimer` (not `steady_clock`) with an explicit baseline | 1 | different wall source |
  | `heur_clock`: the callback's `synthetic_ticks` vs its `running_time` | 1 | different tick source |

  The five it does not cover are named in `effort_secs`'s doc comment so the
  next reader does not re-derive this.

  **`for_each_bound_dual(f)` — PREMISE REFUTED 2026-09-09, do not do it as
  stated.** The entry says "four hand-written lb/ub loops". Counted:
  `ll_var_with_lb_idxs` / `ll_var_with_ub_idxs` are referenced at **53** sites
  across **seven** files (`kkt_reformulation` 14, `ll_presolve` 16,
  `padm_reformulation` 10, `model_builder` 6, `solution_handler` 4,
  `bilevel_greedy` 2, `lambda_bound_derivation` 1), forming roughly 26
  mirrored lb/ub sites. About half are not loops at all but *index decodes*
  (`ll_var_with_lb_idxs[pos]`), which no loop combinator can serve.
  Of those that are loops, the bodies genuinely differ — different constraint
  senses, different RHS signs, different row tags, different pair kinds
  pushed — so one callback would force an `is_ub ? … : …` branch into every
  body: the exact "flatten different control flow behind one name" mistake the
  `refuseUnderComplementarity` correction above identified.

  What IS shared and IS error-prone is the **dual-column layout**
  `[lambda_rows | lambda_lb in ll_var_with_lb_idxs order | lambda_ub in
  ll_var_with_ub_idxs order]`, hand-recomputed as offset arithmetic at every
  site and spelled out as an English contract in two `ll_presolve.hpp`
  comments ("the EXACT column layout dual_lower_level"). The abstraction worth
  proposing is `lb_dual_col(base, pos)` / `ub_dual_col(base, pos)`, not a loop
  combinator — but it touches seven files with four different bases
  (`first_dual_var_idx_`, `aux_base + dual_off`, `n_ll_rows` offsets,
  `mu_lb_pos_` maps) and was not attempted here.

  **`HighsDomainChange::col()`/`row()` — PROPOSED, NOT DONE 2026-09-09.**
  Two reasons, both checked:
  1. The count is 15, not eleven (`HighsSearch` 4, `HighsDebugSol` 3,
     `HighsSymmetry` 3, `HighsImplications` 2, `HighsNodeQueue` 2,
     `HighsCliqueTable` 1) — but that is the smaller point. Accessors would
     **not remove any of them**. Those `if (isRow) continue;` lines are
     semantic filters ("this pass is about column bounds"), not workarounds
     for a missing accessor; a `col()` accessor still needs the filter in
     front of it. The entry's causal claim — that the union field "has forced"
     these patches — is wrong.
  2. `mip/HighsDomainChange.h` is listed in `highs_headers` in
     `cmake/sources.cmake` and is therefore an INSTALLED public header. Adding
     members to it is exactly open finding 5.5, and this section's own
     constraint is to prefer removing fork code from vanilla files over adding
     to them. All 15 sites are vanilla MIP-core files.

  What accessors would actually buy is a *checked read* — `col()` asserting
  `!isRow` would turn a silent misuse into an assert. That is worth having,
  but it is a debug-build behaviour change plus public-header growth, so it
  needs a decision rather than a refactor commit. Proposed, deliberately not
  done.

---

## 8. Test coverage

- **DONE 2026-09-20 (complementarity-cut lane)** `TestCutValidity.cpp` /
  `hbs_unit_cut_validity`: constructs VERIFIED bilevel-feasible points of the
  real KKT model (random HPR vertices -> follower response -> dual completion
  LP -> complementarity forcing -> full row/bound/pair verification), runs the
  solver with the per-cut checker (`HIGHS_COMPL_CUT_CHECK_SOL`, via the new
  `-p off` CLI route) armed on each, and fails on any VIOLATED report, on a
  vacuous run (the checker now tallies "total cuts checked"), or on the clean
  optimum diverging from `reference_optima.txt`. Mutation-tested: a +1e3 rhs
  corruption of every built cut drives the solve to a wrong -245.5 "optimum"
  and the test fails with 27 findings; the same mutation at +0.5 revealed
  (and the test documents) that suboptimal reference points can have their
  violations legitimately suppressed by cutoff-driven domain tightening --
  which is why the optimum-anchor assertion exists. NOT covered by this
  lane: the SD root-aggregate row and the capbound cuts, which do not pass
  through the compl-cut checker -- their validity claims are exercised by
  the existing `hbs-test-sd-bound` / `sd-bruteforce` / `rootagg-delivery`
  binaries.
- **DONE 2026-09-21** `TestLLPresolve.cpp` dispatches on the
  instance stem and covers, each with a hand-derived synthetic instance and a
  mutation check (a broken C1.d ub predicate fails 3 assertions): C1.d
  dominated bounds (ub side, lb side, the slack / non-singleton / fixed-side
  negative controls, `apply_dominated`'s commits), the C1.b forced-row flip
  beside a dead row (data sense + model lambda treatment), C3
  `lambda_fbbt_commit` (exact interval commit on a free column, dead-row pin,
  and the fixed-side-mu skip -- the fast0507 wrong-infeasible bug class --
  with elastic gated off to isolate C3), the `apply_dual_side` dual-column
  index arithmetic (via the `lb_dual_pos`/`ub_dual_pos` layout accessors),
  and `ULPresolve` (leader FBBT + pure-leader dominated-column fixing).
  The three remaining corners are now covered too (each with a firing +
  control assertion, a gate-off mutation, and a reference-optimum end-to-end
  + `_llpoff` arm):
  - **ub-side bound RELEASE** (`synth_release`): FBBT tightens Y1's ub below
    its declared bound (release -> `mu_ub` pinned to 0), Y2's ub stays
    attainable (control); the release row is deliberately non-singleton so
    `dominated_bounds` cannot pin the same column, making the
    `HBS_LL_DEADROWS=0` mutation a clean isolation.
  - **C1.c flip verification** (`synth_c1c`): a released `mu_lb` pins
    `lambda_RF1 = 10`, the relax-and-reverify loop confirms the pin survives
    the candidate's lb being relaxed to `-inf`, and the row flips to `=`
    (free eq dual on the model); the control row `RC` stays a live
    inequality; `HBS_LL_ELASTIC=0` is the mutation. A DYING candidate (pinned
    on the signed pass, dropped under relaxation) is documented
    non-constructible through the loader: every positive lambda pin is rooted
    in a released-mu/fixed-side stationarity EQUALITY that `fbbt_fixpoint`
    re-derives identically after the relaxation, so the drop branch fires
    only for a pin propped by a bare sign bound with no equality root, which
    the stationarity structure cannot produce -- the gate-off mutation
    carries the burden there.
  - **`Gl`/`Hl` stand-down** (`synth_glstand`, unit-level -- the `.aux`
    loader cannot express nonzero `Gl`/`Hl`): injects a `Gl` (and separately
    `Hl`) nonzero into a loaded `InstanceData`, asserts `enabled()` is false,
    no stat fires, the primal box is untouched, and `apply_dual_side` /
    `lambda_fbbt_commit` leave every dual column byte-identical; the
    un-mutated run is the mutation contrast (the duality fix fires). A
    read-only `LLPresolve::enabled()` accessor was added for the positive
    assertion.
  ctest 228/228 (was 219; +3 unit + 3 end-to-end + 3 `_llpoff`).
- **DONE 2026-09-21** ~~Upstream's own unit tests only run with `ALL_TESTS=ON`,
  which is not the default build config.~~ CI now configures with
  `-DALL_TESTS=ON`; verified locally first: 219/219 ctest green including
  `unit_tests_all` (332 upstream test cases, ~1.26M assertions, 13.5 s) on the
  latent-fixes tip -- the fork passes upstream's own suite for the files it
  edits (HPresolve, HighsSearch, HighsDomain, ...). Compile cost ~46 test TUs,
  ccache-absorbed. Local dev builds: add `-DALL_TESTS=ON` when touching
  upstream files.

---

## 9. PARKED (deliberate, with reason)

- **Concurrency.** `complTiming` / `hpresolve_compl_time_global` non-atomic
  globals raced by parallel workers; `DrvTimer` accumulating into plain
  doubles from worker threads; the `nodeProfile()` process-wide singleton;
  `shared_incumbent` publish-order tie-breaks. **Reason:** `-j 1` is the
  default, so none of these is reachable in normal use. Revisit if parallel
  search is turned on.
  **FIXED 2026-09-21 (carved out):** the `heur_spent_` race between the main
  thread and the async greedy lane. Unlike the others it was reachable
  whenever the parallel greedy/PADM overlap ran: the lane charged
  `heur_spent_ += greedy_secs_` at lane end while the main thread charged
  the polish/PADM and REWOUND the counter for the seed pass — so whether the
  parallel pass's greedy spend survived the rewind depended on thread
  timing. Now `heur_spent_` is `std::atomic<Real>` (single-writer: only the
  main thread assigns/charges via `charge_heur_spent`; the lane only loads
  it through `heur_pool_left`), the lane's cost is charged at the JOIN in
  `greedy_candidate` (every join is followed by exactly one call), and
  `greedy_compute_root` resets `greedy_secs_` on entry so a bailed-out lane
  charges 0 instead of re-billing a stale time.
- **Greedy determinism.** `bilevel_greedy.hpp` has zero `det_effort()` uses and
  seven `steady_clock` budgets, so `HBS_DETERMINISTIC` does not actually make it
  deterministic. **Reason:** could not be demonstrated to bite — greedy does not
  fire at all on the instances tried, and repeated runs are bit-identical
  (5/5 and 3/3). Real in the source, unobserved in practice.

## 10. MOOT (code no longer exists)

The lazy SD projected-cut separator (`HighsSdProjectedCuts.cpp`) and the
`HBS_SD_ROOT_GATE` cut-delivery arm were deleted by `origin/bilevel`, which
retires the reviewer findings about `pushGlobalFact` global validity, the
`use_local` node box source, and the `max_shift = kHighsInf` caller. The two
open wrong-optimum reports that motivated the review
(`general20-30-20-20-20-8`, `general30-30-30-20-20-9`) no longer reproduce —
both verified correct on the pre-fix baseline too, so upstream's cut-rework
fixed them, not this branch.
