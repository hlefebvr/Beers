# Propagation hardening: audit findings and how to work on them

> HISTORICAL NOTE (2026-09): the product-link machinery this document
> hardens (`HBS_PRODUCT_PROP`, `HighsDomain::propagateProductTriples`,
> `HighsProductMcCormickCuts`, `remapProductTriples`) was DELETED together
> with the model-resident z columns; no product links exist in the tree any
> more. The complementarity-propagation material remains current, and the
> methodology lessons (widen-first interval products, scale-aware margins,
> mutation oracles) carry over to any future propagator.

Standalone handoff. Everything needed to pick this up cold is here.

The bilevel layer adds propagation that stock HiGHS cannot do, because the
constraints it reasons about are not linear rows: complementarity `s*l = 0` is a
DISJUNCTION, and the product links `z = u*(a'x)` are BILINEAR. Neither survives
into the constraint matrix, so generic row propagation cannot exploit them. The
fork handles both natively (branch on the disjunction, propagate its
implications) rather than reformulating with big-M binaries -- the same choice
commercial solvers make for indicator constraints and SOS1, and for the same
reason: big-M destroys the numerics and weakens the relaxation.

The cost of that choice is that we now own propagation code which makes
IRREVERSIBLE STRUCTURAL DEDUCTIONS ("this dual is zero", "this row binds")
certified by tolerance-laden quantities. This document is the audit of that
code against established practice, plus the rules for working on it.

## Why tolerances matter more here than they look

Certificates are inequalities on column bounds and row activities. Neither is
exact: column bounds are propagation outputs carrying ~feastol (1e-6) error, and
a row activity is `sum a_j * bound_j`, so a per-column error is amplified by the
row's coefficients. These KKT models carry |a| ~ 1e5 -- inherited from the
INSTANCE's leader constraints, not manufactured by the reformulation, though it
does land on reformulation-authored rows such as `lin_sd`. So 1e-6 of column
error becomes ~1e-1 of activity error, and a bare-feastol certificate can fire
on noise.

Classes 2 and 4 of `propagateComplementarity` already guard with
`feastol * max(1, 10 * row_scale)`. Class 1 (column pairs) uses a bare feastol
and that is CORRECT: its certificate is a single structural variable's bound
(for `lb == 0` the pair is literally `y_j >= 0 perp lambda_lb_j >= 0`), so no
summation enters it. SCIP does exactly the same -- `cons_sos1.c`'s
`propConsSOS1` triggers on `SCIPisFeasPositive(SCIPvarGetLbLocal(var))`, a bare
feasibility tolerance with no scale awareness. Do not "fix" class 1; that was
tried and rejected (see the dead ends below).

**Do not confuse this with `HPresolve`'s "class-1 analogue" (item 1 below).**
The node-level class 1 above is a genuine single-variable comparison
(`col_lower_[s] > feastol` against the domain's own bound, no row involved) --
that is why bare feastol is correct there. `HPresolve::complementarityBoundTighten`'s
column-pair rules LOOK the same shape but are certified by `freshImpliedBounds`,
which computes its `lb`/`ub` via row-sum implied bounds
(`(rowLower - resMax)/val`) -- a real summation, amplified further by dividing
by `val`. The "do not fix class 1" rule does not cover that code; see item 1.

## THE HANG: FIXED 2026-08-03 (`870a4ec0a`)

**Resolved. ctest is 34/34 again** -- `hbs_remap_live_product` is green, and
the suite runs in 3.3s instead of 133s (that test no longer burns two 60s time
limits). The repro below finishes in 0.4s of B&B, 1570 nodes, at the reference
optimum -201.513513514. Two related issues are written up below: issue A
(branching on a point that violates the node's own bounds), MITIGATED by
clamping the branching view into the local domain, with the underlying
status acceptance still open; and issue B (the repair block's missing
complementarity test), FIXED. Neither was ever live in the shipped
configuration.

**The defect was ours after all, in `HighsSearch::branch()`: it branched on a
complementarity pair whose child could not tighten the local domain.** Row 21
is already pinned to equality by an ancestor (`dom=[1.53125, 1.53125]`), but
`branch()` measures the row residual against the MODEL bounds
(`model=[-inf, 1.53125]`) -- correct for the leaf test, which must certify the
original constraint -- and the node LP is `kUnscaledDualFeasible`, so the point
it returns VIOLATES that pin (row activity -0.5038696832). branch() therefore
sees residual 2.03 against a dual of 4.8e6, calls the pair violated, and
re-issues the pin it already has. `HighsDomain::changeBound` accepts a
non-tightening bound change when the reason is `kBranching` (both the column
path at `HighsDomain.cpp:2145`/`:2167` and the row path at `:2077`/`:2096`
rewrite `boundval` to the current bound and push it), so the no-op lands on the
domain change stack, `dive()` sees `kBranched`, and descends again on an
unchanged LP. Measured identically at every depth from 312 to >295,000.

The fix skips a pair whose primal-tight child would not tighten the local
domain: the ancestor pin already forces complementarity for that pair
throughout the subtree, so no feasible point is lost, and the violation being
reported is fictitious -- it exists only in a point that violates the node's
own bounds. The leaf test and `addIncumbent` still use the model bounds.

How rare is the triggering state? Counters in the `branch()` complementarity
block, per run:

  | run | block entered | of those, not unscaled-primal-feasible | pairs skipped by the new guard |
  |---|---|---|---|
  | `general20-20-10-20-20-4`, shipped | 807 | 0 | 0 |
  | same + `HBS_PRODUCT_PROP=1 HIGHS_PRODUCT_PROP=1 HIGHS_PRODUCT_CUT_DYN=1e8` | 824 | 2 | 1 |
  | `2AP05-18`, shipped | 33,600 | 0 | 0 |
  | `2AP05-5`, shipped | 14,581 | 0 | 0 |

So ONE skip is what separates "0.4s" from "never returns", and in the shipped
configuration the guard never fires at all. That also corrects the A/B claim in
`870a4ec0a`'s message: it attributed two node-count differences (`2AP05-18`
68173 -> 69071, `OR30x500-0.25_2.dat-50` 7274 -> 7256) to the guard changing
the argmax. It cannot have -- the guard fired zero times on both. Re-measured
on a quiet machine, `2AP05-18` gives **66699 nodes for both binaries**,
reproducibly; `OR30x500` hits the 60s limit, so its node count is wall-clock
dependent by construction (7217 vs 7240 on the re-run, order flipped). The fix
changes nothing outside the state that provokes it.

### Issue A (mitigated): nodes are branched on a point that violates their own bounds

`Status::kUnscaledDualFeasible` is assigned at `HighsLpRelaxation.cpp:1897-1902`
when `info.max_dual_infeasibility <= feastol` but
`info.max_primal_infeasibility` is NOT -- HiGHS solves the SCALED LP and these
residuals are the UNSCALED ones. `scaledOptimal()` (`HighsLpRelaxation.h:357`)
returns true for it, correctly: the objective is still a valid dual bound. But
`evaluateNode` uses `scaledOptimal(status)` to gate the whole node-processing
block and guards only the INCUMBENT path with `unscaledPrimalFeasible`.
Pseudocost observations, the node estimate, and complementarity candidate
SCORING all run on a point that violates the node's own bounds by more than
feastol.

Integer branching is immune, and NOT for a deep reason -- stock HiGHS defends
this exact hazard with one line, `HighsLpRelaxation.cpp:2043`:

    // for the fractionality we assume that LP bounds are not violated
    // bounds that are violated by the unscaled LP are indicated by the
    // return status already
    double val = std::max(std::min(sol.col_value[i], lp.col_upper_[i]),
                          lp.col_lower_[i]);

The candidate value is CLAMPED into the LP bounds before its fractionality is
measured. A column the domain has fixed therefore has `val` at its bound,
fractionality 0, and never becomes a candidate; and for any candidate that does
survive, `lb <= val <= ub` with `val` non-integral, so `floor(val)` and
`ceil(val)` both lie strictly inside the current bounds and BOTH children
strictly tighten. Progress is structural because of the clamp.

The complementarity path had no equivalent. It read `sol[...]` raw, computed
row activity from raw values, and compared the result against the MODEL row
bounds while the branch pins the LOCAL row bound -- three ways for the
already-resolved case to look violated. Hence the hang. It has one now:

### The clamp, adopted (`b1660b57c`)

`branch()` now scores pairs against a point CLAMPED into the local domain,
which is line 2043's medicine applied to the disjunction:
`complementarityPairValue(i, sol, &localdom)`.

  * column values are clamped into `localdom.col_lower_/col_upper_`;
  * the row activity is accumulated from clamped column values AND THEN clamped
    into `localdom.row_lower_/row_upper_`. That second clamp is the load-bearing
    one: no amount of column clamping makes an activity respect a ROW pin. On
    the hang's row -- local bounds `[1.53125, 1.53125]`, activity
    `-0.5038696832` -- measuring against the local bounds alone still yields
    `min(ru-a, a-rl) = -2.035`, and the test compares MAGNITUDES (deliberately:
    a slightly negative part must not hide a real violation), so the pair still
    looks violated. Clamping the activity makes the residual exactly 0 and the
    pair vanishes from consideration on its own;
  * the residual and the branch bound stay measured against the MODEL row
    bounds. The child must make the ORIGINAL row active -- a node-locally
    tightened row bound is not a value at which the model row binds, and pinning
    to it would assert complementarity where the model row is slack;
  * the recorded branching points (`branching_point`,
    `compl_sibling_branching_point`) use the clamped values too: they feed
    pseudocost observations, which should describe the node the child was
    actually cut from;
  * `addIncumbent` and the leaf test pass NO clamp domain. They certify against
    the model, where a clamp would hide a genuine bound violation.

With the clamp, strict tightening stops being a thing to check and becomes a
consequence: a row pair with residual `> feastol` forces the model bound past
the local one on the opposite side, and a column pair with `|value| > feastol`
forces `col_upper > feastol > 0`. Same shape as the integer argument above.

The `870a4ec0a` no-op guard is KEPT behind it, now belt and braces, for the one
case the clamp does not cover: a column pair whose primal side has a negative
lower bound, where `|value| > feastol` can hold at a value the `col_upper = 0`
child does not exclude. Such a pair is malformed anyway -- that child expresses
`s = 0` only for a nonnegative `s`, which is a property of the KKT
reformulation, not something `Highs::addComplementarityPair` enforces. The
guard also stops any future branching decision shape from silently
reintroducing the loop, since `HighsDomain::changeBound` will keep accepting
non-tightening branching bounds.

Measured:
  * ctest 34/34.
  * The provoking repro is Optimal at -201.513513514 in 1571 nodes -- 1570 with
    the guard alone; the one node is the scoring difference at the two
    bad-status nodes.
  * **The guard now fires ZERO times**, in the shipped configuration AND in the
    provoking one where it fired once. The clamp subsumes it there, as intended.
  * A/B against the guard-only binary, seven curated instances, `-r lp-lp -R
    -t 60 -j 1`: identical objectives everywhere, identical node counts on six
    (`general20-20-10-20-20-4` 1534, `K5040W06.KNP` 0, `fast0507_0_100` 1,
    `2AP05-5` 25535, `K5020W17.KNP` 0, `2AP05-18` 72544). The seventh,
    `OR30x500-0.25_2.dat-50`, hits the 60s limit, so its count is wall-clock
    dependent: 7250 vs 7224 here, and 7274/7256 then 7217/7240 across earlier
    pairs of runs, drifting in both directions with the binaries unchanged.

Methodology note, learned the hard way in this section: **only compare node
counts from the same sitting.** `2AP05-18` reported 66699 for both binaries in
one session and 72544 for both in another; within a pair the numbers agree,
across sessions they do not.

### What is still open

  * **The status itself.** Nothing stops `evaluateNode` from processing a node
    whose LP is only scaled-optimal; the clamp makes the complementarity
    machinery robust to it, it does not make the point trustworthy. The obvious
    next lever, if this ever bites again: when pairs are present and the status
    is `kUnscaledDualFeasible`, re-solve that node with
    `simplex_scale_strategy=0` -- justified by the measurement that the setting
    makes the whole instance finish in 0.5s, and cheap because the status is
    rare (2 nodes in 824).
  * **Refusing to branch** on such a node and falling through to the existing
    fresh-LP path (presolve, then primal, then IPM) remains the option NOT to
    take blind: that path is unexercised here (`column == -1` after the
    complementarity block never happened in any run measured), and
    `lpCopy.loadModel()` + `changeColsBounds` reinstates only the local COLUMN
    bounds, so the fresh LP silently drops every row pin and solves a relaxation
    of the node. Its other blocker, a promoted `kOptimal` reaching that path's
    all-fixed prune, is gone with issue B fixed -- the dropped row pins are not.

### Issue B: FIXED (`c439478a0`) -- the repair block now tests complementarity

`HighsLpRelaxation.cpp:2203`, as it was:

    if (fractionalints.empty() && !unscaledPrimalFeasible(status)) {
      ... clamp col_value into the LP's column bounds, round integers ...
      if (mipsolver.mipdata_->checkSolution(fixSol)) {
        const_cast<std::vector<double>&>(sol.col_value) = std::move(fixSol);
        status = unscaledDualFeasible(status) ? Status::kOptimal
                                              : Status::kUnscaledPrimalFeasible;
      }
    }

Three things go wrong together in a bilevel model:
  1. `fractionalints.empty()` is meant to say "nothing integral is left to fix".
     With a continuous lower level there are ZERO integer columns, so it is
     true at every node and the block is armed whenever issue A's status shows
     up. It is the "nothing left to branch on" test for the INTEGER mechanism;
     the disjunction needs its own, which is what the fix supplies.
  2. `checkSolution()` (`HighsMipSolverData.cpp:174`) validates column bounds,
     integrality and ROWS -- never complementarity. A clamped, non-complementary
     point can pass it.
  3. Passing promotes the STATUS, and the status is read far beyond the
     incumbent path: it feeds `unscaledDualFeasible` -> `lower_bound` updates,
     and `branch()`'s all-fixed prune at `HighsSearch.cpp:1634`, which discards
     the node's remaining subtree when `getStatus() == kOptimal`. That prune,
     reached with a promoted status and no branching candidate, is the one
     genuinely dangerous consequence. It is also precisely the path issue A's
     "refuse to branch" option would start exercising -- which is why that
     option was blocked on this one.

Also note the row check inside `checkSolution` compares against
`mipsolver.rowUpper/rowLower`, the MODEL bounds. A point violating a node-local
row PIN therefore passes it -- the same model-versus-node bounds confusion that
produced the hang.

**The fix**: require `complementarityFeasible(fixSol)` alongside
`checkSolution(fixSol)`. The two are the same kind of statement -- what the
REPAIRED point has to satisfy before the status may claim it is primal feasible
-- and `complementarityFeasible` returns true immediately when no pairs are
registered, so pure MIP is untouched.

**WHERE the test goes is the whole point, and it is what the earlier attempt
got wrong.** That attempt put a complementarity term in the ARMING condition,
judging the RAW LP point, and measured it false 100,000/100,000 times: it
disabled the repair outright, which is why it was reverted as undemonstrated.
That result was never evidence against the idea -- it is the expected one. A
node whose disjunction is still open is the NORMAL case; that is what branching
is for. Gating the PROMOTION on the REPAIRED point is the targeted version:
clamping moves the point, so complementarity has to be judged after it.

An alternative was to skip the block wholesale when pairs are present, matching
`HighsPrimalHeuristics` and `feasibilityJump`, which are disabled for exactly
this reason. Rejected: it would also throw away the case where a repaired point
IS complementary, which is a legitimate incumbent.

Measured, arm / checkSolution-pass counters at that site:
  * shipped `general20-20-10-20-20-4` and `2AP05-5`: armed **0** times.
  * the provoking configuration: armed **3** times.
  * a 12-instance sweep (`-r lp-lp -R -t 30 -j 1`): armed on three of them
    (5, 1 and 1 times), zero on the other nine.
  * `checkSolution` passed **0** times anywhere in all of the above.

So the added clause is never even evaluated on these models: the change is
behaviour-neutral insurance against the promotion path, not a search change.
ctest 34/34; A/B on six instances gives identical objectives and identical node
counts on five, the sixth being time-limited (30549 vs 30527).

One thing this does NOT fix, noted for whoever tightens `checkSolution` next:
its row check compares against `mipsolver.rowUpper/rowLower`, the MODEL bounds,
so a point violating a node-local row PIN still passes -- the same
model-versus-node bounds confusion that produced the hang. It is not exploitable
through this block today (the promotion now needs complementarity, which a
pin-violating point fails for the pinned pair), but the asymmetry is still
there.

### What actually happened
Measured on `general20-20-10-20-20-4 -r lp-lp -R -j 1`, links registered:

  `HighsSearch::dive()` descends **without bound** -- depth 2 -> 144,817,
  ~2,000 nodes/s, ~4,000 LP solves/s, objective frozen at -214.9354022,
  no output, and the `-t` time limit NEVER fires even though
  `checkLimits(nnodes)` is called every iteration.

Per-iteration state, sampled every 5000 dives:

    depth=144817 lpstatus=3 branched=1 frac=0 brcol=-1 isRow=0
    nviol=6 maxviol=1 npairs=42 nrowpairs=26 obj=-214.9354022

Reading that: `lpstatus=3` is `Status::kUnscaledDualFeasible` -- scaled-optimal
but NOT unscaled primal feasible. `frac=0` is vacuous (this model has ZERO
integer columns; 177 continuous). `nviol=6, maxviol=1.0` means six
complementarity pairs are violated by a full unit, so there is plenty to
branch on. Yet `brcol=-1, isRow=0`: `HighsSearch::branch()` selected NOTHING,
and still returned `kBranched`. `dive()` accepts that as progress and
descends again, forever, on an unchanged LP.

**RETRACTED: "`branch()` reports a branch it did not make."** It makes one --
`col=21, isRow=1`, printed from inside `branch()` before the push. `brcol=-1,
isRow=0` was read from `nodestack.back()` AFTER `branch()` had already
`emplace_back`ed the CHILD, and a fresh `NodeData` is constructed with
`branchingdecision{0.0, -1, HighsBoundType::kLower}` (`HighsSearch.h:116`), so
those two numbers were guaranteed regardless of what was branched on. The
sample was of the wrong node. Fifth wrong diagnosis; same failure mode as the
other four -- an inference from a plausible reading instead of a measurement of
the thing itself.

### Why the LP looks optimal when it is infeasible
The node LP, captured mid-hang and solved standalone, is `Infeasible` in **15
iterations, 0.00s** -- it is not pathological. Inside the MIP it comes back
`kUnscaledDualFeasible`, because HiGHS solves the SCALED LP and judges
feasibility on scaled residuals; unscaling multiplies them by the scale
factors. `scaledOptimal()` deliberately returns TRUE for
`kUnscaledDualFeasible` (valid for BOUNDING -- a dual-feasible solution still
gives a valid bound), which is fine, but it means callers must not treat such
a node as branchable. Confirmed: `simplex_scale_strategy=0` makes the whole
thing finish in 0.5s in every configuration tried.

The trigger is conditioning: the McCormick separator emits one facet carrying
`a_w = 721836` (a lambda upper bound) into a matrix otherwise topping out at
`1e0`, i.e. dynamism 3.5e12. Removing that one row leaves the LP equally
infeasible with range `[2e-07, 1e+00]` -- so the cut contributes NOTHING to the
logic and ALL of the ill-conditioning.

### Reproduce
    HBS_PRODUCT_PROP=1 HIGHS_PRODUCT_PROP=1 HIGHS_PRODUCT_CUT_DYN=1e8 \
      build/bin/highs-bilevel -i <benchmark-interdiction/general20-20-10-20-20-4> \
      -r lp-lp -R -t 60 -j 1

Before `870a4ec0a` this never returned; it now solves in 0.4s of B&B (1570
nodes, objective -201.513513514, matching the 1534-node shipped configuration).
BOTH env vars are required -- `HBS_PRODUCT_PROP=1`
REGISTERS the links (1534 nodes without it vs 1428 with); a run with only
`HIGHS_PRODUCT_PROP=1` registers nothing and tests nothing. To watch it
finish you needed `HBS_HIGHS_OPTS="simplex_scale_strategy=0"`; that knob was
deleted 2026-09-11, so this now needs a source edit or an added option. At the shipped
`HIGHS_PRODUCT_CUT_DYN=1e5` the provoking facet is rejected and this
configuration is clean -- that is a mitigation, NOT a fix.

### FIVE wrong diagnoses, all recorded in commit messages -- do not re-walk
Each was confidently asserted, then measured false. `629983c01`, `74295da9d`
and `c979e1edd` contain the first three as if settled; they are retracted here.
The fifth (5) was asserted by THIS document and is retracted above.
  1. "The reverted widening fix is unsound / hangs." No -- the widening is
     correct; it only stopped masking the loop.
  2. "Big-M coefficients are the mechanism." No -- the mutated config hangs
     with cuts of dynamism **1** (`z - u <= 0`, coefficients +-1).
  3. "`HighsProductMcCormickCuts` is the broken component." No -- the cut is
     valid and the resulting LP solves cold in 15 iterations.
  4. "One LP solve never returns" / "stuck in the refactor-error loop" /
     "the `branch()` inner candidate loop spins". All three measured false:
     ~4,000 solves/s complete normally; only 1 of 10 gdb samples touched
     `rebuildRefactor`; instrumenting the two `evaluateNode` self-recursion
     sites gave 1 hit and 0 hits, and the `branch()` inner loop gave 0.
  5. "`branch()` returns kBranched with `column == -1`." No -- it branched on
     row 21 every time; the `-1` was the freshly pushed CHILD's default
     decision, sampled from `nodestack.back()` after the push.

The measurements that HELD were counter deltas sampled twice during the hang
and a runtime backtrace of the actual caller. Every failure came from reading
plausible code and inferring. **Measure the caller; do not deduce it.** Note
what finally settled it: printing the decision from INSIDE `branch()`, both
sides of `localdom.changeBound`, with the current bound alongside the value
being set. The one number that broke the case open was `moved=0`.

### Instrumentation recipes that worked (all removed from the tree)
  * `gdb -p` is blocked (`yama/ptrace_scope=1`, no sudo), but gdb debugging its
    OWN child works: launch `gdb -batch -ex run -ex "bt 22" -ex continue ...`
    in the background, then `kill -INT <gdb-pid>` repeatedly.
  * Hard call counts: `-ex "set breakpoint pending on" -ex "b <sym>"
    -ex "ignore 1 100000000"`, then `info breakpoints` TWICE separated by ~14s
    and diff the "already hit" counts. Cumulative totals are worthless here --
    the normal phase does ~30k solves before the hang.
  * Do NOT capture by writing the LP on every solve: the I/O changes the
    search path and the hang stops reproducing. A watchdog thread (one atomic
    increment per solve, dump only after ~6s of no progress) works.
  * Core dumps route to apport on this box and are not usable.

## DONE: the complementarity check is consolidated (`f950813c7`)

The same complementarity-violation test used to be reimplemented INLINE four
times, with no shared helper:

  | site | location | purpose |
  |---|---|---|
  | A | `HighsSearch::evaluateNode()` | leaf feasibility (was canonical) |
  | B | `HighsSearch::branch()` | branching candidate selection |
  | C | `HighsMipSolverData::printDisplayLine()` | the `#Viol`/`MaxViol` display |
  | D | `HighsMipSolverData::addIncumbent()` | incumbent rejection |

(The doc previously listed `HighsPrimalHeuristics.cpp` /
`HighsFeasibilityJump.cpp` as site D. Those only test whether pairs are
PRESENT, to disable the heuristic wholesale; the fourth real copy of the test
was `addIncumbent`.)

All four used `min(|primal|,|dual|) > feastol` -- deliberately NOT the product,
which is scale-sensitive and "falsely trips… wrongly rejecting the optimum"
(site A's own comment).

All four now call `HighsMipSolverData::complementarityFeasible()` /
`complementarityPairValue()`, next to `checkSolution()`. The pair value carries
the row-pair branching data (activity, bound type, bound value), so `branch()`
scores column and row pairs in ONE flat sweep over
`numComplementarityPairs()` instead of two near-duplicate loops. Ordering is
preserved (column pairs first, ties keep the earlier candidate, pseudocost
scoring applies to column pairs only). Having one place to reason about is what
made the hang above findable.

Two traps, both hit while attempting an earlier copy-paste version of this
(reverted, do not resurrect from git); the shipped helper respects both:
  * **`getSolution().row_value` is NOT reliably populated in the node-LP
    context** -- site A says so explicitly and computes row activity by hand
    from `ARstart_/ARindex_/ARvalue_`. A copied check that reads `row_value`
    silently tests garbage.
  * **`checkSolution()` validates bounds, integrality and rows only -- never
    complementarity**, so the repair block at `HighsLpRelaxation.cpp:2203`
    could clamp a NON-complementary point, have it pass `checkSolution`, and
    upgrade its status to `kOptimal`. **FIXED in `c439478a0`** -- the promotion
    now also requires `complementarityFeasible(fixSol)`. Full write-up, including
    why the earlier attempt's placement of that test was what made it look like
    a bad idea, is issue B under THE HANG above.

## Audit findings

Ordered by severity. Item 1 PARTIALLY FIXED (`propagation-hardening` branch)
-- one sub-case remains open by design, see below. Items 2/3 as they apply to
`propagateProductTriples` are OPEN, but the 2026-08-02 re-investigation and
its same-day follow-up establish that THEY WERE NEVER THE PROBLEM: the hang
that blocked them was in `HighsSearch::branch()` (no-op complementarity
branch, fixed in `870a4ec0a` -- see THE HANG above); the over-tight propagator
bounds and the McCormick separator only controlled whether the search reached
the state that triggers it. Item 4 IS fixed and shipped for BOTH propagators
(`propagateComplementarity` already had it; `propagateProductTriples` gained
it in the re-investigation, verified in isolation not to be implicated in the
hang).

**Item 0 -- CLOSED (`870a4ec0a`).** It read: "the product-link machinery
contains a reproducible hang that is NOT in either propagator", and that much
was right -- the hang was in complementarity branching, which the product links
merely steered the search into. It no longer reproduces in any configuration
tried, including the one that provoked it
(`HBS_PRODUCT_PROP=1 HIGHS_PRODUCT_PROP=1 HIGHS_PRODUCT_CUT_DYN=1e8`), and it
is no longer the blocker for turning that machinery on. Items 2/3 can now be
worked on their own merits.

1. **`HPresolve::complementarityBoundTighten` -- same defect, PERMANENT
   fixings. PARTIALLY FIXED.** `HPresolve.cpp:6159`, `eps = primal_feastol` at
   `:6171`. The rules at `:6485-6501` are the class-1 analogue (`lb_s > eps` ->
   fix dual to 0, `ub_l <= eps` -> `changeColUpper(., 0.0)`), certified by
   `freshImpliedBounds` (literally `(rowLower - resMax)/val`) plus a 2-round
   scratch FBBT that chains the amplification un-margined. The row-nonbinding
   test at `:6558` used bare `eps` where the node-level twin uses
   `feastol * max(1, 10*||a_i||_inf)`. Worse than the node-level version
   because the fixings are committed into the model and cannot be backtracked.
   NOT implicated in the known wrong answers (sweeping `HIGHS_COMPL_FBBT_ROUNDS`
   0/1/2/3 changed nothing), but it is the same bug class in the least
   recoverable place.
   **Fixed:** a live (recomputed per call, not read from a stale per-model
   array -- presolve shrinks the matrix as it runs) row-scale lambda
   `rowScale(row)` now margins two well-understood, single-row-hop
   certificates: the four `freshImpliedBounds` `Orig` candidates (margin
   `eps*max(1,10*rowScale(row))/|val|`, applied as an OUTWARD widening of the
   candidate -- same "widen at the source" shape as item 2, so the
   class-1-style bare-`eps` comparisons at `:6485-6501` stay correct because
   the certificate they read now already carries the margin), and the
   row-pairs NONBINDING test's TRACKED half only (`:6607,6613`, the exact
   `getSumUpper/Lower` formula already shipped and validated at the node
   level in `HighsDomain::propagateComplementarity`, copied verbatim rather
   than re-derived): `ru - margin` / `rl + margin` in place of bare `eps`.
   **Deliberately NOT fixed, three gaps, all found or confirmed by an
   independent Fable-model review of the first version of this commit:**
   (a) the scratch floor `lb = max(lb, scratchLb[col])` /
   `ub = min(ub, scratchUb[col])` inside `freshImpliedBounds`, AND (same
   underlying quantity, an inconsistency the review caught) the row-pairs
   NONBINDING test's SCRATCH half (`scratchRowActHi`/`scratchRowActLo`,
   `:6609,6615`) -- a first version of this fix gave the scratch half the
   same `rowScale(row)` margin as the tracked half, which is unsound: both
   read `scratchActHi/Lo`, the output of up to `complFbbtRounds()` rounds of
   chained propagation through DIFFERENT rows each round (the recurrence the
   dead-ends section below found has no fixpoint), and a SINGLE row's scale
   cannot bound multi-row chained error. Both are left at bare `eps` -- an
   honest open gap, not a margin that looks rigorous but launders an
   underivable error.
   (b) the row-pairs PIN-ACTIVE test's `getSumLowerOrig`/`getSumUpperOrig`/
   `scratchRowAct*` OR-clause (`:6653-6674`) is left at its ORIGINAL bare
   `eps`. A first attempt margined it the same way as nonbinding and was
   WRONG: caught in review before shipping (see the new rule below) --
   pin-active proves a near-EQUALITY claim against the row's OWN bound, not a
   robust-gap claim, and mirroring nonbinding's sign would have made the
   trigger EASIER to satisfy as the row's coefficient scale grows, i.e.
   strictly LESS safe than the eps it replaced. The correct direction
   (`ru + margin` / `rl - margin`) was derived but not shipped because there
   was no time this session to rule out it being simply vacuous on the
   instances that matter; `lb_l > eps`, the other and more general reason to
   pin (dual provably positive), is already hardened via the
   `freshImpliedBounds` fix above, so this gap is narrower than it looks.
   (c) NEWLY FOUND by the review, not fixed: the tracked half's OWN inputs
   are not as clean as the node-level analogy assumes. `impliedRowBounds`'s
   `implVarUpper`/`implVarLower` per column (consulted inside
   `getSumUpper`/`getSumLower`) are populated by `checkImpliedBound`
   (`:849-898`) as `(rowBnd - residualAct)/val` with NO outward margin at
   all -- only a minimum-improvement gate, not an error allowance -- and
   that margin, if one existed, would need to be scaled by the SOURCE row
   feeding that particular column's implied bound, which can differ from
   `rowScale(row)` (the CURRENT complementarity row's own scale). This is
   stock, non-bilevel-specific HiGHS presolve infrastructure used far beyond
   this function, so fixing it here is out of scope; it means the "copied
   verbatim from an already-validated node-level formula" argument for the
   tracked half is weaker than it looks, because the node-level formula's
   inputs (`col_lower_`/`col_upper_`, propagation outputs this session
   worked to margin properly) and presolve's `implVarUpper`/`implVarLower`
   are not actually the same quality of input. Tracked here rather than
   silently trusted.
   **Validation:** `ctest -j1` (34/34); the three named repro instances plus
   `bmilplib_310_10` bit-identical to baseline (objective and node count) at
   pure defaults, single-threaded; a 24-instance stratified sample from
   `curated-test-set` (2AP05/K50/OR/neos/xuLarge/general20/supportcase
   families) at a 20s cap, single-threaded, sequential, baseline vs this
   branch: 16/24 bit-identical, 8/24 differed, ALL 8 accounted for as benign
   -- 6 are `Time limit reached` runs with identical objectives and node
   counts within a few percent (wall-clock timing jitter under a loaded
   shared machine, expected for time-capped runs), 2 are `Time limit reached`
   runs with different (both non-optimal, neither claims a proof) incumbents,
   and one (`xuLarge900-5`) showed two "Optimal" claims 0.0022 apart on an
   objective of ~134 -- initially alarming, but that is a relative gap of
   ~1.6e-5, well inside the default `mip_rel_gap` (1e-4), i.e. squarely
   within the solver's own optimality criterion, not a soundness bug; repeated
   runs of baseline ALONE, unrelated to this branch, reproduced BOTH values
   depending on machine load, confirming it is pre-existing solver behavior.
   A full-corpus A/B against the CPLEX SOS1-KKT validator, as this item
   originally called for, was NOT run this session (a shared machine had a
   benchmark in progress) and remains the outstanding follow-up before this
   fix should be trusted at the same level as the rest of the audit.

2. **No directed rounding in `propagateProductTriples`. FIX BUILT, VERIFIED
   SOUND, THEN REVERTED -- a validated hang, not a validated fix, is what
   shipped here. Read this before touching the function again.**
   `HighsDomain.cpp` ~2836-2848 accepted an improvement of `> margin` and then
   applied exactly `zub`/`zlb`, un-relaxed. Standard practice is to round
   derived bounds OUTWARD so a tightening is never tighter than mathematically
   valid. There is in-repo precedent doing it correctly: the OBBT path relaxes
   every refined bound by `1e-9*(1+|v|)` at the source
   (`kkt_reformulation.h:128-153`), added after a razor-tight bound cut off
   the true optimum on `miblp_20_20_50`.
   **Attempt 1** widened only the nominal winning corner by its own
   sensitivity and was about to ship, then an independent Fable-model review
   found it unsound: when `u` and the expression `e` both straddle zero, the
   error-widened box's true extremum can land at a DIFFERENT corner than the
   nominal argmax/argmin, and that corner's own (potentially far larger)
   sensitivity was never consulted -- re-derived by hand and confirmed with a
   concrete counterexample (`ulo=-1e6, uhi=10, elo~-1e-4, ehi=10`: nominal
   winner ~100, but the losing corner's true widened value reaches ~100099,
   ~900000x past attempt 1's margined bound of ~110).
   **Attempt 2** (the mathematically correct fix, and the one worth reviving):
   widen `u` and `e` FIRST by their respective errors (`err_e =
   feastol*L1(expr)`, the same per-column-feastol-amplified-by-coefficient
   model item 3 calls for; `err_u = feastol`, a single structural variable
   per the class-1 reasoning above), THEN take the standard 4-corner interval
   product over the WIDENED box. This is the textbook-correct way to do
   interval error propagation -- exact by construction over whatever box you
   feed it, so it cannot miss a corner the way attempt 1 did. Re-verified
   against attempt 1's counterexample by hand: correctly bounds the true
   ~100099 value this time. `ctest` 34/34, the four named repro instances
   bit-identical to baseline, and a 24-instance sweep all passed.
   **Then, during a wider stress-test pass (motivated by residual caution
   after the attempt-1 near-miss), attempt 2 was found to HANG
   DETERMINISTICALLY** -- 5/5, and 3/3 with explicit `-j 1`, ruling out
   threading -- on `general20-20-10-20-20-4` with `-R`, once the product
   links are actually REGISTERED (`HBS_PRODUCT_PROP=1`) and the propagator is
   enabled (`HIGHS_PRODUCT_PROP=1`). Root-caused with `gdb` on the live, hung
   process (`ptrace` works on gdb's own child even under
   `yama/ptrace_scope=1`): the stall is NOT in this function's own fixpoint
   loop at all -- the backtrace shows it stuck deep inside STOCK HiGHS's
   simplex code, `HEkkDual::assessPossiblyDualUnbounded` ->
   `HEkk::proofOfPrimalInfeasibility` -> `HighsSparseMatrix::
   productTransposeQuad`, i.e. computing a Farkas-type infeasibility
   certificate for one specific LP relaxation. A magnitude cap on the applied
   bound (refuse to apply a finite tightening past `1e10`, on the theory that
   an astronomically large finite bound is exactly the kind of numerically
   hostile output this document warns about) was tried and did NOT fix it --
   diagnostic prints of every tightening near the hang showed nothing more
   extreme than a legitimate ~8.7e6, ruling out "an extreme applied value" as
   the mechanism. **Note the direction: widening the inputs makes the derived
   bounds strictly LOOSER, so attempt 2 clamps LESS than the reverted-to code
   and still hangs where that code does not.** That points away from "the fix
   computes something wrong" and towards the changed bound VALUES steering
   the search into an LP that trips a pre-existing weakness in stock HiGHS's
   Farkas-certificate routine -- by analogy with the
   compl-cut-globalization-bug precedent, a different propagator that "merely
   perturbed the search into a basis" where an unrelated, pre-existing bug
   fired. That routine is core, non-bilevel simplex code; diagnosing a
   stock-HiGHS internals bug is out of scope for this document. Since the
   propagator is DEFAULT OFF, reverting attempt 2 entirely (back to the
   pre-session code, verbatim) costs nothing in shipped behavior while
   eliminating a real, reproducible hang.
   **CORRECTION, recorded the same session:** the first write-up of this item
   (and its commit message) blamed the hang on combining the propagator with
   `HBS_PRODUCT_PROP_DEBUG=1`. WRONG, retracted. That variable only gates
   one-time `fprintf`s; measured, `HBS_PRODUCT_PROP=1` with and without it is
   bit-identical (1428 nodes both ways). The variable that matters is
   `HBS_PRODUCT_PROP=1`, which REGISTERS the links -- 1534 nodes without it
   versus 1428 with, i.e. without it this propagator is structurally inert.
   The stress test that "cleared" attempt 2 before the hang was found had set
   only `HIGHS_PRODUCT_PROP=1`, registered nothing, and therefore tested
   nothing: a vacuous instrument, exactly what the first rule below warns
   about, committed by the same session that wrote the rule down.
   **State left in the tree at that point:** the ORIGINAL, un-widened,
   un-margined-correctly implementation, unchanged from before this
   document's audit.

   **RE-INVESTIGATION, 2026-08-02, second session.** Two corrections to the
   account above, then a new root-cause finding that changes the prognosis.

   First, a documentation-accuracy correction: the claim that "attempt 2's
   full text is preserved in this branch's git history" is WRONG. Direct
   inspection of commit `629983c01` (the one `74295da9d` reverted) shows its
   `propagateProductTriples` diff computes the UNWIDENED 4-corner product
   first, finds the nominal argmax/argmin corner, and margins ONLY that
   corner by its own sensitivity -- that is attempt 1's algorithm (the one an
   independent review had proven unsound), not attempt 2's "widen the box
   first" algorithm. So the specific code that was committed-then-reverted
   was attempt 1, not attempt 2; attempt 2 genuinely never reached git (it
   was validated by hand against the counterexample and, per the account
   above, in an uncommitted working-tree state that stress-testing then
   caught). This session re-implemented attempt 2 from its description here
   to re-run the investigation on the actual intended algorithm.

   Second, with a faithful attempt-2 re-implementation (widen `u`/`e` by
   `err_u = feastol`, `err_e = feastol*L1(expr)` first, guard `std::isinf`
   before subtracting/adding at the sentinel, THEN take the standard 4-corner
   product over the widened box), the hang reproduces exactly as described:
   deterministic, on `general20-20-10-20-20-4 -R -j 1`, confirmed via the
   `[product-links] registered 10 ...` line so this is not the vacuous-run
   failure mode the rules section warns about. `gdb` (six SIGINT samples over
   ~24s of the hang, `gdb -batch -ex run -ex bt --args ...` in the background
   then `kill -INT <gdb-pid>`) shows the stall is NOT parked on one
   instruction: it cycles through repeated `HEkkDual` construction, `~HEkkDual`
   destruction, `HEkk::computeDual`/`computePrimal`, and -- notably --
   `HEkk::factorSolveError` immediately followed by `HEkk::rebuildRefactor`
   (a genuine "the current factorization broke down, refactorize" recovery
   path firing repeatedly), before eventually landing in
   `HEkk::proofOfPrimalInfeasibility` -> `HEkk::getMaxAbsRowValue`. This is a
   full, repeated LP-resolve cycle churning under real numerical trouble, not
   a tight spin in one function.

   Third, and this is the new result: **the hang has nothing to do with any
   bound VALUE the fix computes.** A build that ran attempt 2's exact widened
   arithmetic but declined to ever apply the result (an ablation flag that
   `continue`s before the `changeBound` calls whenever the widened `zub`/`zlb`
   exceeds a magnitude threshold) hung identically even with the threshold
   set to `1e-7` -- verified via a per-application trace print that fired
   ZERO times across the whole run, i.e. the propagator made no bound changes
   at all in that configuration, with the item-4 dynamism guard also disabled
   (`HIGHS_PRODUCT_PROP_DYN=1e300`) so it cannot have been declining anything
   either. So a magnitude cap (already tried once, at `1e10`, and now also
   ruled out far more aggressively) is not the fix, and neither is the
   dynamism guard.

   The decisive control: forcing the **ORIGINAL, completely unmodified**
   `propagateProductTriples` implementation (attempt2 flag off, zero
   fix-specific code involved, byte-for-byte the algorithm this document had
   already shipped) to skip its own `changeBound` calls -- via a `continue`
   inserted right before the existing margin checks, touching nothing else --
   reproduces the SAME deterministic hang, at the same node. Bisecting by
   `z_col` (suppressing only the lower half of the affected product-result
   columns, then only the upper half) left the run clean in BOTH halves
   individually; only suppressing enough of them together reproduced the
   hang. So this is not "one triple's tightening is load-bearing"; it is an
   aggregate propagation-strength effect.

   **Conclusion.** This specific instance's search (`general20-20-10-20-20-4`,
   `-R`, `-j 1`) is only stable while it keeps receiving (most of) this
   propagator's real tightenings AT THEIR CURRENT, NOT-RIGOROUSLY-MARGINED
   STRENGTH. The currently-shipped bound is slightly tighter than
   mathematically justified (that is precisely items 2/3's complaint), and on
   this instance that extra, technically-unsound aggressiveness is an
   ACCIDENTAL workaround for a separate, pre-existing fragility in stock
   HiGHS's dual-simplex refactorization / Farkas-certificate path. Making the
   deduction rigorous (attempt 2, or the even blunter "just apply fewer
   tightenings") removes exactly the slack that happened to route the search
   around that fragility. This is the same PATTERN the compl-cut-
   globalization-bug precedent already established (a propagator perturbing
   the trajectory into a pre-existing landmine) but a sharper and more
   surprising instance of it: the perturbation here is a REDUCTION in
   propagation strength, not a change in propagation direction or magnitude,
   and it is a genuinely aggregate effect (bisection found no single
   responsible triple). That means no local, propagator-side variant that
   preserves the required soundness margin can be trusted not to trip this on
   some instance -- there is no per-triple carve-out to reach for, because no
   single triple was shown to be the cause. The two remaining honest paths
   are (a) harden the stock `HEkk` refactorization/Farkas-proof path directly
   (the `factorSolveError`/`rebuildRefactor` churn is a concrete, small lead
   for whoever owns that code, but it is out of scope for this module), or
   (b) add an outer time/iteration circuit breaker around a stalled node
   LP-resolve so a hang degrades to a slow solve or a clean error instead of
   never returning -- note `HighsLpRelaxation::run`'s existing
   `resolve_on_error && allow_recovery_resolve_` recovery path (present for
   `HighsStatus::kError` returns) never gets a chance to fire here, because
   the hang never returns at all. Item 2/3 stay OPEN; do not re-attempt a
   margin/rounding variant without first deciding which of (a)/(b) to pursue,
   since bisection here argues a differently-tuned margin is exposed to the
   same failure mode by the same mechanism.

   **FOLLOW-UP, same day, and it LOCALISES THE CULPRIT TO OUR OWN CODE --
   read this before acting on (a) or (b) above.** The re-investigation's
   controls are all reproducible, but its conclusion stops one level short.
   The propagator is not merely "an accidental workaround for a stock-HiGHS
   fragility" -- the thing that actually hangs is
   `HighsProductMcCormickCuts`, the fork's OWN separator
   (`HIGHS_PRODUCT_CUTS`, **default ON**). Measured on
   `general20-20-10-20-20-4 -R -j 1`, `HBS_PRODUCT_PROP=1` throughout so the
   links are registered:

   | propagator | product cuts | result |
   |---|---|---|
   | ON, applying | default (1e8) | Optimal, 1428 nodes, 0.46s |
   | **OFF** | default (1e8) | **HANGS** (2/2) |
   | ON, applications skipped | default (1e8) | **HANGS** |
   | **OFF** | `HIGHS_PRODUCT_CUTS=0` | Optimal, 1534 nodes, 0.46s |
   | ON, applications skipped | `HIGHS_PRODUCT_CUTS=0` | Optimal, 1534 nodes |

   The propagator does not need to be involved AT ALL: row 2 has it disabled
   entirely and still hangs. Turning the SEPARATOR off fixes it in every
   configuration. So this was never a propagator bug, and items 2/3 are not
   the guilty party -- they were only ever the thing that stopped masking it.

   The masking mechanism, confirmed by cut counts: in the healthy
   propagator-applying configuration the separator emits **0 Product
   McCormick cuts (88 calls)**. The propagator's `z` tightenings make the
   McCormick facets non-violated, so there is nothing to separate. Remove or
   loosen those tightenings and `z` stays wide, facets become violated, the
   separator emits them, and the LP that results drives stock dual simplex
   into the `factorSolveError`/`rebuildRefactor` churn the re-investigation
   backtraced. That is why a REDUCTION in propagation strength -- of any
   kind, by any margin formula -- triggers it, and why bisection found no
   single responsible triple: the relevant quantity is "how many facets
   become violated", which is aggregate by nature.

   `HIGHS_PRODUCT_CUT_DYN` sweep in the minimal repro (propagator OFF):
   1e8 HANG, 1e7 HANG, 1e6 HANG, 1e5 clean, 3e4 clean, 1e4 clean. But at
   every clean threshold the run emits **0 cuts and matches
   `HIGHS_PRODUCT_CUTS=0` exactly (1534 nodes)** -- i.e. on this instance
   every facet the separator would emit has dynamism above 1e5, so tightening
   the guard does not filter bad facets from good ones, it just disables the
   separator. The instance's own matrix range is `[1e0, 1e5]`, so that
   dynamism is inherent, not manufactured. **Do not "fix" this by lowering
   the `HIGHS_PRODUCT_CUT_DYN` default and calling it a filter; measure the
   cut count before believing any such change retains separator strength.**

   Revised next step, replacing (a)/(b): characterise the facets the
   separator emits in the hanging configuration (`HBS_PRODUCT_PROP=1` alone,
   which is the MINIMAL repro -- no propagator needed, so it is much easier
   to instrument than anything above). Are they valid? What is the actual
   coefficient structure that wrecks the basis? This is fork code we own in
   `highs/mip/HighsProductMcCormickCuts.cpp`, roughly 200 lines, with an
   `emitFacet` lambda that already computes the dynamism ratio and is the
   obvious instrumentation point -- a far more tractable target than stock
   `HEkk` internals, and it does not require touching items 2/3 at all.
   Note the separator is default-ON but structurally inert unless links are
   registered (`HBS_PRODUCT_PROP=1`, default off), so shipped defaults are
   NOT exposed to this today -- but anything that turns link registration on
   by default inherits this hang, which is now the single strongest argument
   against defaulting the product-link machinery on.

3. **Product-clamp margin is relative to the wrong quantity. Same status as
   item 2** (folded into the same fix; the 2026-08-02 re-investigation found
   the same root cause applies to any variant that reduces this propagator's
   current tightening strength, not specifically to this fix's margin
   formula).

4. **No dynamism guard on either propagator. FIXED for BOTH `propagateComplementarity`
   and `propagateProductTriples` (the latter added 2026-08-02, independent of
   items 2/3).**
   Neither refused a numerically hostile row/expression the way
   `HighsProductMcCormickCuts` does (`HIGHS_PRODUCT_CUT_DYN`, 1e8). Refusing
   rows with extreme `max/min |a|` is the standard big-M defence.
   `propagateComplementarity`'s row-pairs classes 2/4 now refuse a row
   exceeding dynamism `HIGHS_COMPL_PROP_DYN` (default 1e8), using a new
   `HighsMipSolverData::minAbsRowCoef` tracked alongside the existing
   `maxAbsRowCoef` (no row rescan -- same discipline as the row-pairs margin,
   which already learned that lesson once at `HighsDomain.cpp:2989`). This
   half is shipped and validated: it was never implicated in the hang (the
   hang reproduces via `propagateProductTriples`/`-R`, a completely different
   code path from the row-pairs loop this guards).
   `propagateProductTriples` now has the equivalent guard
   (`HIGHS_PRODUCT_PROP_DYN`, default 1e8, same env var name as the row
   version), landed SEPARATELY from items 2/3 after the 2026-08-02
   re-investigation explicitly tested it in isolation: on the repro instance,
   at both the default 1e8 threshold (never fires; `ctest` 34/34, repro
   bit-identical at 1428 nodes) and a deliberately aggressive threshold of 10
   (forces real refusals; still 1428 nodes, still no hang). It cannot
   reproduce the item-2/3 failure mode by the mechanism found there, because
   it only ever DECLINES a tightening -- it never adds slack to, or removes
   strength from, a tightening that would otherwise have been applied at its
   current (unmargined) value. This is the "dynamism guard alone is a
   strictly-safe partial win" case the task considered, and it verified out.

5. **Inference reasons forfeited.** All fork deductions pass
   `Reason::unspecified()`. Traced: `kUnknown` is treated like `kBranching` in
   `resolvable()`, `explainBoundChange()` and `explainInfeasibility()`, so
   conflict clauses stay VALID but weaker, and an infeasibility caused by a
   complementarity deduction skips conflict analysis entirely. SCIP requires
   every propagator to supply a reason (`cons_sos1.c` passes the constraint plus
   an `inferinfo` naming the variable that forced the fixing, replayed by
   `consRespropSOS1`). Strength issue, not soundness.

6. **Activity drift** -- no recomputation counter or validity flag (SCIP marks
   activities unreliable after N updates). Mitigated by upstream's
   `HighsCDouble` activities plus `renormalize()` before each pass, and
   `getMin/MaxActivity` return +-inf when infinite contributors exist, which
   fails both certificates in the safe direction. Accepted as inherited design.

7. **Clean, do not "fix":** minimum-improvement thresholds are present where
   they matter; `HighsSdCapBoundCuts` guards `submip`, column-space width, and
   `leader_obj >= lower_obj - feastol`; cap-bound and McCormick cuts emit with
   `propagate=false`; OBBT safe rounding as noted in item 2.

## Rules for working on this code

Learned expensively. Ignoring them produced four confident-but-false diagnoses
and one merged-blocked bad fix in a single session.

* **Prove an instrument can FAIL before trusting its silence.** Every false
  conclusion came from a check that never fired. Construct the broken case,
  show the instrument catches it, then believe a green run.
* **For this module specifically, "the feature is ON" needs TWO env vars, and
  getting it wrong makes every test vacuous.** `HBS_PRODUCT_PROP=1` REGISTERS
  the product links (without it there are no triples, so both consumers are
  structurally inert no matter what else is set); `HIGHS_PRODUCT_PROP=1` then
  enables the node-local propagator over them. `HBS_PRODUCT_PROP_DEBUG=1` is
  cosmetic -- one-time `fprintf`s, bit-identical results. A run that sets only
  the second proves nothing about the propagator. Confirm the
  `[product-links] registered N ...` line is present in the output before
  drawing ANY conclusion, positive or negative. This rule exists because the
  session that wrote it "cleared" a fix with a 10x stress test that had
  registered zero links, then found the fix hangs deterministically the moment
  the links were actually registered.
* **`HighsDebugSol`'s three known breaks are FIXED or stale — but it has
  newer ways to be silent.** Re-audited 2026-08 when conflict work needed it
  as an instrument. The historic list read: `resetDomain()` clears
  `conflictingBounds` on every `installNode`; `changeRowBound` never calls
  `boundChangeAdded`; only the global domain is registered. Current status:
  (1) a non-issue — the replay in `setDomainChangeStack` re-tags branch
  changes with `Reason::branching()`, so the bookkeeping is rebuilt after each
  clear; (2) resolved by design in S6 (`f8b678760`) — row changes are
  deliberately untracked, with `hasRowChangeOnStack` tolerance added to
  `boundChangeAdded`/`nodePruned`; (3) stale — worker local domains are
  registered at `HighsMipSolver.cpp:522/675`.
  **The ways it can now check nothing, all measured:**
  - `activate()` indexes `orig_model_->col_names_` with no size check, and if
    the name lookups all miss, `debugOrigSolution` stays all-zero, trivially
    passes the S6 complementarity gate, and prints `debug sol active` for a
    solution that is not the optimum. The gate is defeated by exactly the case
    it was added to catch.
  - The window closes early: `newIncumbentFound()` deactivates as soon as an
    incumbent matches the debug objective, so on instances where a root
    heuristic finds the optimum immediately only a sliver of checks run live
    (measured: **71 of 10693**). Always report the LIVE call count, never just
    the absence of an abort. A usable trick is a debug solution the run will
    never match — e.g. a better incumbent from a longer run — which is sound
    because `addInfeasibleConflict` uses a cutoff-free LP-infeasibility ray.
  - Widening the window is not currently possible: with either widening
    harness `nodePruned`'s `assert(!conflictingBounds[&localdomain].empty())`
    fires **with the feature under test switched off**, most likely because
    node-local complementarity/SD cuts exclude the debug solution with no
    tracked bound change.
  - ~~`optimizeLpNodeWarmFast` (`Highs.cpp`) calls `invalidateInfo()` and never
    restores `info_.valid`, so `returnFromOptimizeModel`'s
    `assert(have_info == true)` aborts **every** assert-enabled build before it
    reaches tree search.~~ **FIXED 2026-09** on branch `soundness-fixes`: the
    lane is now `Highs::optimizeLpNodeResolve` and sets `info_.valid` after a
    successful solve (solveLp has already filled the fields this path's
    consumers read, so the full path's `callLpKktCheck` is deliberately not
    re-run).  The workaround knob named here no longer exists: `HBS_NO_RESIDENT_LP`
    was renamed AND inverted to `HBS_NODE_LP_FAST`.
* **`assert` is dead here.** `CMakeLists.txt:251-260` adds `NDEBUG` whenever
  `CMAKE_BUILD_TYPE` is Release OR UNSET (it forces Release when unset), so
  `-UNDEBUG` in `CMAKE_CXX_FLAGS` can never win. Use a non-Release build type,
  or `fprintf`.
* **The debug solution is remapped into PRESOLVED space in `runSetup()`.**
  Anything reading it earlier compares original-space values against presolved
  indices -- that produced a false "the remap is corrupt" diagnosis.
* **Do not fix numerics by disabling presolve, disabling restarts, or widening
  global tolerances.** A margin-widening attempt fixed one instance and
  introduced a wrong answer on another at pure defaults.
* **Validation:** `check/bilevel/ab_compare.py`; NO-VERDICT (both runs
  time-limited) is NOT agreement; build baselines in a separate worktree and
  `ldd`-verify each binary resolves its own `libhighs.so.1`; ground truth is the
  CPLEX SOS1-KKT validator, because a 197-instance sweep against it found a
  wrong answer every internal check passed. Two DIFFs that look alarming
  usually are not, and are worth ruling out BEFORE treating them as
  regressions: a `Time limit reached` incumbent that differs between two
  runs is expected search-order noise, not a bug (neither run claims a
  proof); two DIFFERENT "Optimal" values on the same instance can both be
  correct if their gap is within `mip_rel_gap` (default `1e-4`) of the
  objective magnitude -- check that arithmetic before chasing it as a
  soundness bug, and if still suspicious, re-run the SAME unmodified binary
  several times under the SAME (loaded) machine conditions before blaming
  new code, since wall-clock-gated heuristics/restarts can make even
  unmodified code's search path (and which "good enough" incumbent it
  settles on) depend on machine load.
* **When copying a margin formula onto a certificate with a different
  SHAPE, re-derive the sign -- do not copy the shape.** A margin that
  protects a "provably far from the bound" claim (nonbinding: understating
  the best case is the danger, so demand the estimate clear a BIGGER gap)
  and a margin that would protect a "provably AT the bound" claim
  (pin-active: overstating how close activity is forced to be is the danger,
  which needs the OPPOSITE-signed correction) look identical in the code
  (`row_bound +/- something`) but need opposite signs. Caught in review this
  session before shipping: an initial pin-active fix copied the nonbinding
  margin's shape verbatim and made the certificate STRICTLY WEAKER than the
  bare `eps` it replaced (easier to satisfy as the row's coefficient scale
  grows) -- the opposite of the intended hardening. When in doubt, re-derive
  from "which direction does this specific estimate's error need to be
  wrong in for a false positive," not from what a nearby, differently-shaped
  fix did.
* **A doc claiming "the code is preserved in git history" is a claim to
  VERIFY, not trust.** This document asserted attempt 2's full text was
  preserved in the commit `74295da9d` reverted. It was not: that commit is
  attempt 1's algorithm (single-corner margin), not attempt 2's (widen-the-
  box-first). `git show <commit> -- <file>` and read the actual diff before
  relying on a "it's in history" pointer, especially across a session
  boundary where the claim was written by a different context than the one
  reading it.
* **When a fix's INPUTS are provably fine (widening only ever loosens a
  bound) but a hang still reproduces, do not stop at "the values must be
  steering the search wrong" -- test whether NO values at all (the
  propagator made a complete no-op) reproduce it too.** Here, declining every
  single tightening the fix would have applied (verified via a trace that
  fired zero times) hung identically to the fix running normally. That
  redirected the entire investigation: the mechanism was a LOSS of an
  existing propagator's strength, not anything the new code introduced or
  computed. Bisect by literally forcing the CURRENT, unmodified,
  already-shipped code to no-op (one `continue`, nothing else touched)
  before concluding a new fix's arithmetic is responsible for a hang it
  reproduces.

## Dead ends -- do not re-walk

* Making class 1's trigger scale-aware. Fixed one instance, INTRODUCED a wrong
  answer on `general20-20-10-20-20-8` at pure defaults, and SCIP uses the same
  bare-feastol trigger. Rejected.
* Deepening the amplification recurrence. It has no fixpoint
  (1e5 -> 5e6 -> 5e11 -> ...) and correctness is NON-MONOTONE in the round
  count, so no truncation is an error bound.
* Blaming `propagateProductTriples` for the `general20-30-10-20-20-4` wrong
  answer. It was the globalized cut (`67086304d`); the propagator never clamped
  the optimum away, verified over ~99k node evaluations.
* Blaming the presolve index remap. The triples' identity holds exactly at the
  optimum in presolved space.
* (2026-08-02) Capping the widened bound's applied MAGNITUDE, at 1e10, at 1e4,
  at 1, and finally at 1e-7 (i.e. declining virtually every application).
  None fixed the hang; the last makes the propagator a full no-op and still
  hangs, which is what redirected the investigation (see the rule above).
* (2026-08-02) Disabling the item-4 dynamism guard during the ablation
  (`HIGHS_PRODUCT_PROP_DYN=1e300`) to rule it out as the mechanism -- still
  hangs with it fully disabled, so it is not the guard either; separately,
  item 4 alone (no widening at all) does NOT hang at any tested threshold.
* (2026-08-02) Looking for a single load-bearing triple/`z_col` to carve out.
  Bisected by suppressing the lower half and upper half of the affected
  `z_col`s separately -- both halves individually left the run clean; only
  the combined loss reproduced the hang. There is no single triple to
  special-case around.
* (2026-08-02) Pure CPU busywork (extra `sin()` calls, no logic or state
  touched) as a stand-in for "does generic timing perturbation alone explain
  it": up to 10,000 iterations/triple had zero effect (bit-identical 1428
  nodes); 1,000,000 iterations/triple perturbed the trajectory but to a
  DIFFERENT, still-fine outcome (1349 nodes), not the specific hang. Recorded
  because it shows the search is timing-sensitive in general on this
  instance, but that generic overhead is not a working stand-in for
  characterizing THIS failure -- the decisive experiment was suppressing the
  existing propagator's own applications directly (see above), not adding
  unrelated work.

---

# Migrated from source comments (2026-08-14)

# propagation_hardening narrative moved from core presolve source comments

## Scratch-floor margin: measured amplification (from highs/presolve/HPresolve.cpp, complementarityBoundTighten / freshImpliedBounds)

The scratch floor (`lb = max(lb, scratchLb[col])`) is left UNMARGINED because
scratchLb/Ub can be the result of up to complFbbtRounds() rounds of chained
propagation through DIFFERENT rows each round, and this module's own
investigation found that recurrence has no fixpoint: successive rounds'
worst-case amplification measured 1e5 -> 5e6 -> 5e11 on the case that
motivated it.  There is no derived, defensible per-round error bound to apply,
and inventing one would be exactly the kind of unverified fix the hardening
rules warn against.  Everything else in the function reads a SINGLE row's
activity or one-hop residual, the well-understood amplification model already
validated at the node level, and is margined (feastol * max(1, 10*row_scale),
scaled by 1/|val| for per-column candidates).

## Row-nonbinding certificate: review history of the scratch half (from highs/presolve/HPresolve.cpp, complementarityBoundTighten, row-pair rules)

The SCRATCH half of the row-nonbinding test is deliberately left at bare
`eps`, NOT given the scale-aware margin.  Caught in review: an earlier version
of the hardening fix gave it the same margin, and that was inconsistent with
the function's own policy in `freshImpliedBounds`, which explicitly declines
to margin the scratch floor because `scratchActHi/Lo` are the output of up to
`complFbbtRounds()` rounds of chained propagation through DIFFERENT rows --
the same recurrence the dead-ends investigation found has no fixpoint.
`rowScale(row)`, a SINGLE row's coefficient scale, cannot bound multi-row
chained error; using it there would launder that same underivable error
through a margin that looks rigorous but is not.  Left at bare `eps` for the
same reason the scratch floor is: an honest open gap, not silently sound.

The TRACKED half is a plain row activity compared against a row bound -- the
same shape as the node-level twin in HighsDomain::propagateComplementarity --
so it gets the same scale-aware margin (item 1): a bare eps chains with the
column-pair deduction into excluding eps-complementary optima on
big-M-coefficient rows exactly as it did at the node level, and unlike there
the presolve fixing is PERMANENT (cannot be backtracked).

## Row-pin-active certificate: why the near-equality half stays at bare eps (from highs/presolve/HPresolve.cpp, complementarityBoundTighten, row-pair rules)

The `getSumLowerOrig`/`getSumUpperOrig`/`scratchRowAct*` half of the
pin-active test is deliberately left at bare `eps`, not given the `margin`
used for nonbinding just above, even though it looks like the same shape.  It
is not: nonbinding proves activity can never REACH the bound (a robust-GAP
claim, where understating the best case is the risk a bigger margin protects
against).  Pin-active proves the opposite -- activity can never be anything
BUT AT the bound -- which is a near-EQUALITY claim against a value (`ru`/`rl`)
the row constraint itself already upper/lower-bounds activity by.  Widening
this side the same way would mean requiring the estimate to clear the bound by
a row-scale-amplified margin BEFORE firing, i.e. demanding activity provably
OVERSHOOT its own row limit -- not analyzed carefully enough in that session
to be confident it is not simply vacuous on the instances that matter (a wrong
guess that turns out too weak is silent and unmeasured, exactly the failure
mode the hardening rules warn about).  Left as future work alongside the
still-open scratch-floor gap rather than shipped unverified.
# Staged from source comments: propagation hardening (product McCormick separator)

## Product-cut dynamism default 1e5: the hang and the sweep (from HighsProductMcCormickCuts.cpp, productCutMaxDynamism)

DEFAULT LOWERED 1e8 -> 1e5 (2026-08-02) after this separator was found to
HANG the solver.  The McCormick multipliers here are variable BOUNDS
(uhi/whi/ulo/wlo), so a dual variable with a huge-but-finite upper bound
puts that bound straight into the row as a coefficient -- i.e. the separator
quietly reintroduces the big-M rows the whole fork exists to avoid (see the
opening of propagation_hardening.md), and 1e8 was far too loose to catch it.

Measured on general20-20-10-20-20-4 (-r lp-lp -R -j 1, links registered via
HBS_PRODUCT_PROP=1): the run emits exactly ONE distinct facet, dynamism
7.22e5, carrying a_w = 721836 taken from a lambda upper bound, as a
node-local cut.  It is mathematically valid -- plain McCormick from
(uhi - u)(w - wlo) >= 0 -- but adding it drives stock HiGHS's dual simplex
into a repeated factorSolveError/rebuildRefactor cycle that never returns.
Sweep: 1e8/1e7/1e6 hang, 1e5 and below clean.

Cost of the tighter default, measured over the instances where links
actually register: 2AP05-1, K5020W01.KNP and bmilplib_310_10 emit no facets
at either threshold; 2AP05-13 emits 6 and keeps all 6 at 1e5 (their dynamism
is already below it).  Node counts identical in every case.  So on the
corpus tested this rejects only the pathological facet.  NOTE this is a
4-instance sample -- a full-corpus A/B is still owed before treating the
separator's value at this threshold as settled.

This mitigates the symptom, not the underlying fragility: a VALID row should
not be able to hang the simplex, so there is a stock-HiGHS robustness bug
here too.  Refusing to hand it big-M rows is the right move for this fork
regardless.

Related: the HBS_PRODUCT_CUT_DIAG facet dump is kept permanently (not
temporary) because the separator is known to be able to hang the solver by
emitting a big-M row and the dynamism default is tuned off a 4-instance
sample -- the next person here will want to see exactly what is being
emitted.  Free when the variable is unset.
# Propagation hardening — narratives moved from highs/mip (staging)

## Row-bound harvest poisoning the implication stores (from HighsImplications.cpp, computeImplications)

ROW-bound changes (complementarity row pins from
HighsDomain::propagateComplementarity, and anything else the bilevel
row-branching machinery puts on the stack) are not variable implications and
must not be harvested: every implication store (clique table, VLB/VUB
tables, implications[loc]) is COLUMN-indexed, so a row entry would be
misread as a bound on the column sharing the row's index. Observed on
cclw/interdiction40-7 (-r mip-lp, HBS_BOUND_PAIRS=1, restarts on): probing
x_39=1 pinned ROW 41 active (lb:=1) and the harvest loop stored it as the
unsound VLB "col41 >= x_39", while a pin of ROW 12 under x_10=1 became the
unsound clique "x10=1 => x12=1" (row index 12 naming a binary column), which
pruned the true optimum and let the solve claim Optimal 335 against a true
150. Stock HiGHS never had row changes on the domain stack; the filter
restores that invariant for the harvest.

## The no-op-child infinite dive (from HighsComplementarityBranching.cpp, candidate no-op guard; formerly HighsSearch.cpp)

What the removed loop was: HighsDomain::changeBound ACCEPTS a non-tightening
bound when the reason is kBranching, so a child that changes nothing still
lands on the domain stack and dive() reads it as progress. Measured on
general20-20-10-20-20-4 with the product links registered: row 21 pinned to
[1.53125, 1.53125], node LP kUnscaledDualFeasible returning row activity
-0.5038696832, so the pair looked violated against the MODEL bounds and the
same pin was re-issued at every depth from 312 to >295,000. The
tightens-the-local-domain guard also covers the one case the clamp does not:
a column pair whose primal side has a NEGATIVE lower bound, where
|value| > feastol can hold at a value the `col_upper = 0` child does not
exclude (such a pair is malformed anyway: that child expresses "s = 0" only
for a nonnegative s).

## Complementarity backtrack must fix the sibling, never the integer flip (from HighsComplementarityBranching.cpp, openComplementaritySibling; formerly HighsSearch.cpp backtrack)

The second child of a complementarity branch fixes the sibling (dual)
variable -- never the integer-complement flip, which would turn the
disjunction (s = 0 OR lambda = 0) into (s <= 0 OR s >= 1) on a continuous
column and silently lose every solution with s in (0,1). The other two
backtrack variants had this handling; its omission in the third made whole
feasible regions disappear and produced spurious Infeasible results (e.g.
general20-20-10-20-20-4).

## CORRECTION (2026-08-02): product propagator is sound; default-off is performance (from HighsDomain.cpp, propagateProductTriples)

An earlier version of the comment claimed this propagator was UNSOUND, on
the strength of general20-30-10-20-20-4 reporting "Optimal" 525.505655878
against a true 524.806826689 whenever it was enabled. That attribution was
WRONG and is retracted. The wrong answer came from shifted-apex
globalization publishing an invalid complementarity intersection cut into
the global pool (fixed in 67086304d: the gate ignored rays dropped under a
margin-relative noise floor whose entity had been widened to an unbounded
global range). This propagator merely perturbed the search into a basis
where that cut got built -- it never clamped the optimum away. Verified
directly: with a debug-solution build carrying the true optimum, every
tightening this propagator applied in a node still containing that optimum
was checked, and ZERO of them excluded it across ~99k such evaluations; the
triples' identity z = u*(a'x) also holds exactly at the optimum in presolved
space (0/10 violations). With 67086304d in place the instance is correct
with this propagator ON.

What the default rests on now is measurement: 42 instances across 2AP05 /
K50* / bmilplib / general20, all registering links and all solving to
optimality, geomean node ratio 1.03x -- 7 clearly better, 4 clearly worse,
29 neutral, and exactly 1.00x on every bmilplib instance. Roughly 3% of
nodes is not worth a default change, but it is a performance question worth
re-measuring. Note the flag is
structurally inert on tree-*/rndgraph-*: HBS_SD_EXACT skips -R there, so the
links never register and prop=0 vs prop=1 is bit-identical -- do not cite
that family as evidence either way.

## Three attempts, two wrong diagnoses (from HighsDomain.cpp, propagateProductTriples)

Items 2/3 of propagation_hardening.md were twice built and twice backed out
after the solver hung deterministically on general20-20-10-20-20-4 -R.
Extensive bisection established that the hang had NOTHING to do with any
bound this function computes: forcing the ORIGINAL, unmodified code to
merely SKIP its own applications reproduced the identical hang with no
fix-specific code present. That pointed the blame at "this propagator's
over-tight bounds are load-bearing for stability", which was wrong too.

The actual culprit was HighsProductMcCormickCuts. Its McCormick multipliers
are variable BOUNDS, so a dual column with a huge finite upper bound emitted
a big-M cut row (measured: one facet, coefficient 721836 taken from a lambda
upper bound, dynamism 7.2e5) that drove stock HiGHS's dual simplex into a
non-terminating factorSolveError -> rebuildRefactor cycle. The product
propagator's un-margined tightenings were MASKING it: with them applied, no
McCormick facet is ever violated and the separator emits nothing (0 cuts in
88 calls). Any weakening -- a rigorous margin, or bluntly skipping
applications -- unmasked it, which is why a REDUCTION in propagation
strength appeared to cause a hang and why no single triple was ever to
blame. Fixed at the source by tightening that separator's dynamism default
(1e8 -> 1e5); items 2/3 then land with no interaction.

The lesson worth keeping: this propagator being slightly too aggressive was
hiding a real bug elsewhere. Do not treat "it got slower/less stable when I
made this rigorous" as evidence the rigour is wrong.

## Widen-first interval product: why post-hoc margins are unsound (from HighsDomain.cpp, propagateProductTriples)

Widening BOTH inputs by their errors FIRST and then taking the 4-corner
interval product is item 2's outward rounding, done at the source: the
interval-product identity is exact over whatever box it is given, so a box
that already contains every value the true u and e could take yields a z
range containing the true z. Margining only the corner that happens to win
on the UNWIDENED box is not equivalent and is unsound when u and e straddle
zero, because the widened box's extremum can move to a different corner
(measured: nominal winner ~100 versus a true widened ~100099). The old gate
also assumed err was driven by |zub|; it is driven by the expression's
coefficients, err(e) <= feastol * L1(a).

The anti-churn floor on applying the tightening is scale-aware ONLY --
correctness is carried by the widening. A flat 10*feastol floor was tried
and needs ~1e10 fixpoint rounds to shrink a ~1e5-scale bound in
feastol-sized steps, which is its own (separate, measured) hang.

## Complementarity propagation mask history (from HighsDomain.cpp, propagateComplementarity)

Deduction classes (HIGHS_COMPL_PROP): 1 = column pairs, 2 = row residual
nonbinding -> dual zero, 4 = dual positive -> pin row active. Default 5
(1+4). With the scale-aware trigger margins, every PAIRWISE combination
(masks 3, 5, 6) is sound: the margins dominate the tolerance amplification
through big-M row coefficients (~1e5 on big-M instances) that previously let
1+2 chain into excluding every eps-complementary optimum (observed: no
incumbent in 100k+ nodes on general20-20-10-20-20-4 with the old masks 3/7).
Mask 6 (2+4) is a sound alternative (best on general20-20-20-20-20-8,
slightly worse elsewhere). Mask 7 (all three) still churns on
general20-20-10-20-20-4 -- the three-way cascade exceeds the pairwise
margins -- and is not recommended. The dual-positive trigger with bit 2
active and a bare-feastol margin re-created the no-incumbent cascade on the
same instance.

## Row-scale reuse perf history (from HighsDomain.cpp, propagateComplementarity)

The row inf-norm used in the margins is maintained per model as
maxAbsRowCoef; rescanning the row per certificate repeated that work on
every one of the ~1e6 propagate() calls. The dual-column inf-norm bound
(lam_scale) used to be recomputed behind a linear search over every row for
the pair's known index, which dominated the whole solve: O(numRow) per pair
per call, 74% of instructions on interKP-400. Both now reuse the
precomputed values; the max(1.0, .) floor keeps the margin unchanged for
rows whose norm is < 1.

## Row-pair dirty set (2026-09-15)

`propagateComplementarity` filtered the COLUMN pairs through a dirty set but
scanned every ROW pair on every call.  On neos-4722843-widden that is
107,867 row pairs per `propagate()`; a propagation-only probe sweep there
spent 99.8 % of its time in that loop (sampled), and every node propagation
paid the same tax.

Mechanism (mirrors the column-pair scheme in `HighsDomain`): the shared
`ComplPairAdjacency` now also maps row -> row pairs and col -> row pairs
where the column is the dual, plus a per-column flag "appears in a row that
has a pair" (built from the row-wise matrix; conservative all-set when that
is not built yet).  A row pair's rules read the row's activity bounds, the
dual's bounds and the row's own bounds, so `doChangeBound` marks the dual
pairs of the changed column and the pairs of every row the column appears
in (flagged columns only; the walk is the column's own entries, the same
order as the activity update already done there), and `doChangeRowBound`
marks the row's pairs.  The pass is the column code verbatim: full scan on
the first call / adjacency rebuild, dense flag walk at dirty fractions
above 1/8, otherwise an ascending-index heap sweep with the cursor rule, so
visitation order equals the historic loop and `domchgstack_` is
bit-identical.

Knobs: `HBS_COMPL_ROWDIRTY=0` restores the full scan; `HBS_COMPL_ROWDIRTY_CHECK=1`
re-runs the full scan after the filtered pass and prints `[rowdirty-check]
MISSED n` for any firing the filter skipped.

Verification: 0 missed firings under the check mode on widden, xuLarge800-2,
bmilplib_410_8, bmilplib_460_5 (whose fixings are all row pins),
nursesched, mushroom and co-100 with the recommended probe configuration;
on/off runs bit-identical in nodes, fixings, objective and tree LP
iterations on all 17 of 23 instances that finish (the 6 others are
time-limited and wall-clock dependent by construction).  Speed: widden's
sweep of 8580 evals 3.55 s -> 0.16 s (work meter 467 M -> 15.6 M units);
nursesched wall unchanged within noise (80.6 / 82.4 s on vs 78.4 / 88.0 s
off, identical trajectories).
