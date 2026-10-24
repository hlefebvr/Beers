# Measured negatives: what was tried, and what it measured

**Read this before proposing an improvement.** Several obvious-looking ideas in this solver
are already-measured losses, and a few are measured *unsound*. Each entry below says what was
tried, what it measured, and why — so the next person can disagree with the evidence rather
than rediscover it.

This file is deliberately not a plan or a work list. It records closed questions. Per-flag
negatives with their measurements live in [`solver_options.md`](solver_options.md), marked
**NEGATIVE** in the evidence column; the subsystem docs carry the positive design history.

A note on what "measured" means here: a time-limited incumbent is sensitive
to wall budget and machine load. Matched-budget gap/bound progress can be
reported descriptively, but differing timeout incumbents are not objective
disagreements or proof of a code regression. See
[Measurement methodology](#measurement-methodology) at the end — ignoring it has produced
false conclusions in both directions, including entries that had to be withdrawn from this
very file's predecessors.

---

## 1. Approaches measured and rejected

### Branching

**The max-product rule is the baseline, not a shortcut.** Score `|s|·|λ|`, the complementarity
residual. `pseudocost`, `probe` (probe-seeded pseudocost) and `maxminviolation` all measured
*worse* on the interdiction/general family, by large margins on some instances, with rough
parity on bmilplib. `maxminviolation` discards magnitude and ties coarsely; pseudocost is a
poorly-matched signal for complementarity. All three are kept as opt-in knobs. The external
literature on pair branching (Yu–Mitchell–Pang; Fischer–Pfetsch, for SOS1) arrives at the same
product rule independently, and adds to it rather than replacing it.

**Pair strong branching: nodes down, wall-clock not.** Depth-gated strong branching over the
top-k residual-product candidates cuts nodes substantially (≈26% sgm on the full interdiction
set, up to 71% on individual instances, correctness clean) but costs ≈21% wall-clock, because
the benchmark solves sub-second and the trial LPs are pure overhead. The win comes from
single-child domain reduction on refuted sides, not from re-picking — strong branching mostly
*agrees* with max-product's ranking, which is a confirmation of the rule. On tree/rndgraph it
is null outright: dual bounds bit-identical with and without, in 8 of 8 runs. Separately, a
rerun on tree-heavy instances found node throughput down 3–10× for an exit gap equal or worse
on every instance. Kept opt-in. The one untried refinement is an *adaptive* trigger (fire when
the tree explodes or the gap stagnates) rather than a static depth gate.

**Anchored strong-branching trials: do not re-propose.** Reusing an anchor basis across trials
(probe-style) gives bit-identical trial gains and ≈26% fewer nodes, but no wall-clock win —
the per-trial cost is genuine simplex work plus a fixed per-solve setup, not restore cost — and
it exploded 2 of 49 trees because post-episode solver state legitimately differs (degenerate-
vertex drift). Two durable lessons: strong-branching trial overhead has no removable fixed
cost, and any change perturbing post-episode LP state risks tree blow-ups on plateau-
hypersensitive instances.

**Dual-degeneracy tie-breaks are family-specific.** Re-picking within a product-tie window by
tableau-row-norm-rescaled product measured negative at a wide tie window (nodes +7.3% sgm,
some instances +80%) and a wash at a narrow one, with one real family win on
knapsack-interdiction. A family-portfolio knob at best, gated off. The related cloud-diameter
variant was not built, because this family split is itself evidence that geometric tie-breaks
do not generalize here.

**λ-cleanup share is the noise floor.** Varying it gives 10 better / 11 worse — not a lever.

### Probing and propagation

**The probe dual-side LP skip has no sound win under the SD block.** It was worth ~14–16% on
one family before the root-aggregated SD block became the default. The block's McCormick rows
are structural coupling rows and trip the skip's soundness gate on 100% of dual forces, so it
never fires; the knob and its diagnostics were deleted. One gotcha worth keeping if anything
like it is rebuilt: coupling can be a *model* row, so such a gate must scan all rows, not just
appended ones.

**LP-futility and cap-out probe rules cost time.** Measured +10% geomean. With the probe LP
switched off, the propagation-only remainder finds more fixings, the root LP lands on a
different vertex, and the root cut loop then grinds hundreds of rounds at the same bound. Both
rules are opt-in. (The root separation loop running hundreds of rounds without moving the bound
is a real finding in its own right — see [Open cautions](#4-open-cautions).)

**Complementarity probing is sound but inert without finite λ bounds — and this is
structural.** The KKT reformulation decomposes into a primal block (x, y, s in the original
rows) and a dual block (λ in the stationarity rows), coupled *only* through the pair
disjunctions. Probing λ = 0 propagates only in the dual block and s = 0 only in the primal
block, so union commits need the pair-rule bridge; with every λ unbounded above, dual-block
interval arithmetic is starved. Probing fires (55 commits on one interdiction instance, the
first technique to fire there at all) without resolving pairs or improving solves. The unlock
is finite λ upper bounds, not a better probing rule.

**Node-LP block decomposition: rejected.** Warm dual simplex already reclaims the benefit, and
the block coupling anti-correlates with tree hardness.

### Presolve

**Piece-uniform dual presolve: rejected on structure, not on implementation.** The theory is
sound — dual reductions are LPCC-valid iff their certificate holds in every branch piece — and
it would let dual fixing, dominated columns and stuffing run instead of the blanket
`hasComplementarity()` gates. It is rejected because in the KKT reformulation the only
non-member columns are the leader's `x`, and on every benchmark family `x` appears in the
lower-level rows, whose duals must be treated as free. The certificates then essentially never
fire: a large audit surface for approximately zero payoff. Revisit only if instances with a
large decoupled leader-only block appear.

**Pinned dual columns: measured, then declined.** 15–20% of dual columns are dead, but fixed
columns are already presolve's cheapest reduction, so the change was not worth its complexity.

### Strong duality, cuts, and the −R block

**Reduced-cost fixing cannot rescue a vacuous −R block — closed negative, structurally.** Of
the instances where the coverage gate refuses the block, the overwhelming majority are blocked
by lower-level *equality*-row duals, which are created free (`[-inf, +inf]`). Reduced-cost
fixing cannot reach them for two independent reasons: equality rows are never registered as
row pairs, so the tightening never visits the column; and the tightening bails on an infinite
lower bound regardless. The gate is all-or-nothing, so one free dual sinks the block
permanently — one instance has 874 of 875 links reachable and dies on the one that is not.
`row_pairs` is *not* the SD-link set, and treating it as such is the trap here.

**Term-level mixed-selection overestimators: the structural verdict was wrong, and the cuts
still do not pay.** An early sweep concluded "mixable rows = 0 everywhere". A full-collection
sweep refutes that: interdiction is 100% diagonal, so mixing is impossible there in any bound
regime, but only ~5% of general-bilevel instances are diagonal and ~14% already have a
structurally mixable row in the shipped bound regime — rising to ~44% under Slater dual bounds,
because the real blocker is unbounded λ rather than structure. The instructive part is *why*
the first verdict was wrong: it undersampled and conflated two independent blockers (diagonal
C, which no bound regime fixes, and unbounded λ, which dual bounds do). The follow-up A/B
nonetheless found the mixed cuts do not pay off on the family that unlocks most. Worth knowing
if anything revisits the structure gate: HiGHS post-presolve reports all-bounded duals on a
set of instances where the reformulation-side gate still sees unbounded ones, so presolve
derives dual bounds the gate never imports.

**Slater-type aggregate dual bounds measured negative** on the curated set in both their apply
and certificate-row forms (the row form inert, identical on every common instance). The
measurement predates both a deadline fix and a later default change, so it is no longer a
measurement of current code — but it is the reason the mechanism is opt-in.

### Heuristics

**The PADM improvement round is inert on interdiction, and raising the penalty cannot fix
it.** Across 277 root-PADM attempts on an assignment-interdiction family, every one did
exactly one improvement round and all but one exited on maximum penalty. The reason is
structural: the penalty multiplies "stay complementary with the *current* λ", so when the
alternation reaches a fixed point, jumping the penalty to its maximum cements the basin it is
meant to escape. Opening at penalty 1, 64 or 1000 returns the identical point. The only live
axis is the seed, and no seed dominates — flipping primal↔dual helped two instances markedly
and *hurt* a third. Local-improvement modes are inert here (the stall happens before locality
matters) and IPM initialization is uniformly much worse. Four further in-loop mechanisms were
measured at exactly zero. Anything built here must be funded from *idle* budget: attempts cost
milliseconds on the small family but seconds on large instances, where an unbounded restart
ladder added ~18% total wall-clock re-deriving the identical point.

---

### Node LP matrix bookkeeping

**Universal canonical row identities slow short-row positioned updates.**
Local serial replay controls on 2026-10-15 (`76711277fc` versus
`ddf8a95d3a`, five alternating pairs) reduced xuLarge1000-1 restore
repartition time by about 30%, but increased OR30x250's warm positioned-update
time from 8.7 ms to 17.0 ms. The added dependent CSC-to-canonical lookup is
worth avoiding on short rows. Use canonical identities only for long-row
matrices; retain direct CSC identities otherwise. These loaded-Mac kernel
measurements do not establish an aggregate solver speedup. See the
[position-map contract](node_lp_ar_position_update.md#row-local-map-identities).

**Rounding-changing warm re-solve persistence: removed as inert.** Two
default-off gates from the persistent-HEkk branch were measured seed-paired
on 2026-10-16 (set50: 50 curated-espresso instances stratified by family,
120 s, `-j 1`, seeds 1-3, each seed against a same-binary control, #20 stack
`e394cf995f`; campaign `highs-bilevel-evaluation/scratchpad/stack-eval-20261016/` (REPORT.md, an-set50-seeds.txt; motherbase `results/se16-s50-*`, unfinalized)).
`HBS_EKK_DUAL_PERTURBED_REUSE` (reuse or update the previous final rebuild's
perturbed duals) gave a pooled time ratio of 1.001 with **identical trees on
40 of 40 solved instances in every seed** and time-limit node rates of
0.988-0.991; combined with `HBS_FREEZE_GUARD_TREE` it was again 1.001 and
40/40 identical. It fires only while the random vectors stay frozen, and
the perturbed `computeDual()` it skips is already cheap after the ordered
row PRICE. `HBS_EKK_PRIMAL_DELTA` (one aggregate FTRAN for changed nonbasic
values) gave 0.997 (per seed 0.973 / 1.011 / 1.007) while changing about half
the trees; its pooled time-limit node-rate gain of 3.7% is drayage alone, an
instance whose totals drift between identical runs. Set-level seed noise is
about 5% and time-limit node rate +-1.5%, so neither is distinguishable from
noise. The local replay controls that motivated them (warm-group CPU 0.70-0.85
with all gates) did not survive into end-to-end time. Both gates, their
counters and the relative-tolerance checker lane were removed; trace V8-V10
keep their slots as reserved values. Do not re-propose without a mechanism
that also removes a real per-node cost on the current stack.

**Tree-only frozen-randvec guard (`HBS_FREEZE_GUARD_TREE`): removed, never
default.** The default guards latch random-vector freezing off for the
resident node LP once its windowed mean re-solve iteration count exceeds 24;
the HEkk backstop also samples the root's cut-loop re-solves and so latched
during the root on 4 of 5 captured traces. The knob sampled only warm tree
node solves (excluding solves from a reinstalled basis) and switched the
backstop off for that solver, which kept the tree frozen on cap6000 and ic97.
It changes tie-breaking, so trees differ. set50 (2026-10-16, 50
curated-espresso instances, 120 s, `-j 1`, seeds 1-3, seed-paired against a
same-binary control; campaign
`highs-bilevel-evaluation/scratchpad/stack-eval-20261016/REPORT.md`): solved
time 1.001, pooled time-limit node rate 1.078, but driven by ic97 (+15-23% on
every seed), while neos-950242 was 5-16% slower on every seed (its warm
solves take ~100 iterations, so both arms latch; the knob latches after 16
tree solves instead of 10, and the extra frozen solves shift the trajectory).
tl43 (2026-10-16, 40 stratified time-limit instances with a tree from
`fbbt-dualfix2-300` plus the 3 set50 time-limit ones, 120 s, seeds 1-3;
`scratchpad/followup-20261016/REPORT.md`, PR #26): time-limit node rate 1.019
(per seed 1.075 / 0.994 / 0.990), 1.009 with an early-trip fix for the late
latch, and no newly solved instance. Gains appear only where the tree stays
frozen (ic97 1.18, cap6000 1.10), which is not distinguishable from seed
noise at set level. Removed on 2026-10-17 with its external-guard hook in
HEkk/Highs/`HighsLpBackend`; the default frozen-randvec feature and both
default guards are unchanged, and the node-LP trace keeps the knob's header
slot as reserved. Do not re-propose without a per-instance mechanism that
predicts where a frozen tree stays healthy.

**λ-cleanup per-call simplex choice and path-keyed bases: closed, never
default.** Two levers on the pair-branching cleanup LP: choosing primal
instead of dual simplex per warm solve (`CHOOSE_SIMPLEX`, with a structural
size guard: primal only if n+m < 3000 or nnz >= 1.9(n+m)), and restarting
from the basis stored for the current path prefix (`PATH_BASIS`, 16 MiB per
worker, deepest-first eviction). Both change the λ vertex and so the tree.
set50 (2026-10-16, pre-interface build, 120 s, `-j 1`, seeds 1-3, against a
same-binary control; `highs-bilevel-evaluation/scratchpad/followup-20261016/`):
both on gave solved time 0.985, time-limit node rate 1.22, cleanup 0.82x
ms/call and 0.75x iterations/call; espresso (1 seed) 1.003/1.011 with
time-limit node rate 1.07, and some trees moved a lot (air04 10.6 -> 20.3 s).
Lungo on the LP interface (2026-10-18, metalgearray, 264 instances, 300 s,
1 seed, re-port 422771f547 vs #25 c6e59b4ffd;
`scratchpad/pr25-pr24-lungo-20261018/reports/RESULTS.md`): 238 vs 239 solved
(ic97_potential_50_50 lost after its tree grew from 108k to over 519k nodes),
SGM 0.997/0.999, cleanup 0.88x ms/call and 0.82x iterations/call, time-limit
node rate 1.003 (1.13 without two outliers). kp/interKP cleanup LPs get
slower per call (1.12-1.18x), and the guard admits nursesched's 35k x 11k
cleanup LP, where primal costs 1.79x per call. Closed with PR #24 (commits
reachable via its PR ref). Do not re-propose without a guard that predicts
per-iteration primal cost and seed-paired evidence on solved time; cheaper
cleanup calls alone did not convert into solved-time gains.

**Omitting immutable primal-snapshot validation: mixed, not retained.** On
2026-10-17, `ad2d8955cd` removed repeated finite/numeric checks of immutable
primal snapshots on top of the zero-RHS snapshot saving (`c85cad3dc0`, PR #29).
The finite-publication invariant and bitwise input comparisons preserved the
reported search work, but the extra optimization did not consistently pay.
On metalgearray, 264 Lungo instances, 300 s, four single-threaded jobs pinned
to separate L3 domains, the combined candidate reduced common-solved SGM10
by only 0.20% versus unchanged PR #23; the simpler candidate reduced it by
0.44%. Both retained 239 optimal / 25 time-limit results and identical
nodes, LP iterations and synthetic ticks on all 239 common solves. These
subpercent single-sweep differences alone do not establish a stable ranking.
Seven rotating isolated repetitions on two OR5x500 instances, including one
on two CPUs, found the extra change about 0.67-0.75% slower than the simpler
candidate in median process CPU, despite earlier selected-case gains on
2AP and OR30x250. A 10% OR loss in the combined full sweep did not recur
in those controls; its cause remains unproven. Retain only the four-line
zero-RHS profitability guard and the original reuse validation. This is a
measured profitability decision, not a correctness rejection. Raw pins,
reports and scripts: evaluation `scratchpad/overnight-node-lp-20261017/`
(`PRIMAL_V2_ISOLATED.md`, `PRIMAL_OR_REPEATS.md`, `PRIMAL_V1_FULL.md` in
`reports/`). No option or default changed.

---

## 2. Unsound reductions — do not re-enable

**Forcing a row active from an implied λ bound.** Triggering on `implColLower[λ_i] > ε` and
pinning the row active (or fixing a column slack) turns *every* instance where it fires — the
whole bmilplib family and others — from `Optimal` into spurious `Infeasible`. `implColLower`
is an implied/soft bound, **not** a committed global lower bound on λ, so hard-fixing the
complementary side from it is invalid. The same defect applies to folding the outer
stationarity fixing in on the same certificate. A sound variant must gate on a committed hard
bound (`col_lower_[λ_i] > ε`) or on derived finite λ bounds — the former is safe but
essentially never fires without finite λ bounds, which is the same dependency as probing
above. The code was removed; the fresh-interval fixpoint rewrite supersedes it soundly.

There is a second lesson buried in this entry. An earlier note claimed the rule was
"empirically inert / byte-identical". That was wrong twice over: both test binaries
dynamically linked the same `libhighs.so`, so the two presolve versions were never actually
compared, and the check script treated `Infeasible` as a pass. Both traps are now in
[Measurement methodology](#measurement-methodology).

**A scale-aware margin on the column-pair rule-2 trigger: implemented, measured, reverted.**
Requiring `> feastol · max(1, 10·λ_scale)` instead of the bare `col_lower_[λ] > feastol`, to
match the row-pair rules, had a measured cost and no measured benefit (one instance +63%
nodes; the other movers were all time-limited runs, where repeated runs on a *single* binary
spread wider than the pre/post gap). The durable part of the finding is that the derivation
behind it is contested: the evidence says "symmetric with the row-pair rules" is probably the
wrong symmetry. Anyone revisiting this should settle the scaling direction first, rather than
re-implementing the same margin.

---

## 3. Premises measured false

These were reported as defects or refactors and did not survive checking. They are recorded so
they are not re-reported.

- **A `for_each_bound_dual(f)` combinator over "four hand-written lb/ub loops".** There are 53
  references across seven files, roughly 26 mirrored sites, and about half are not loops at
  all but index decodes, which no loop combinator can serve. Of the real loops, the bodies
  genuinely differ — different constraint senses, RHS signs, row tags and pair kinds — so one
  callback would force an `is_ub ? … : …` branch into every body. What *is* shared and
  error-prone is the dual-column layout `[λ_rows | λ_lb | λ_ub]`, hand-recomputed as offset
  arithmetic at each site; that, not the loops, is the thing worth a named abstraction.
- Several suspected desyncs, budget and guard defects were measured false on inspection
  against the tree: a flags/pairs desync in `shrinkProblem`, an integral shift on
  complementarity members, duplicate `(row, col)` entries, a tick budget armed only at
  iteration 0, a wall-clock clamp on every tick budget, a missing size guard on the violated-
  pair query, and a stored-conflict check said to skip its worst case. One refutation in this
  class was itself later found to be wrong — which is the strongest argument in this file for
  re-deriving from the tree rather than trusting any entry here, including this one.
- **"The λ-cleanup auxiliary LP loses its DSE weights after a primal solve."** An
  aux-branch measurement (dual simplex at about 89 µs per iteration after a primal or
  path-basis solve against 65 µs otherwise) suggested this. On the node-LP stack with the
  sparse fast lane (draft PR #19, 2026-10-15) a per-solve diagnostic on xuLarge1000-1,
  drayage-25-23_0_100, OR30x250-0.25_6.dat-50 and enigma-0.500000 found every warm aux solve
  to be dual simplex with steepest-edge weights present at entry, no top-level primal solve
  and no DSE-to-Devex switch; only the one or two cold logical-basis solves per run start
  without weights, where unit weights are exact. Primal iterations occur only as the dual's
  own cleanup. The observation belonged to the unmerged `CHOOSE_SIMPLEX`/`PATH_BASIS`
  experiment; there is nothing to carry. (On drayage each aux call does pay a second,
  unscaled cleanup solve of 34-56 iterations with about 1 ms of setup; removing it would
  change results, not just speed.)

---

## 4. Open cautions

Not closed, and worth knowing before building on the mechanisms they touch.

**Complementarity-substituted SD candidates once cut off a true optimum, and the cause was
never diagnosed.** On a row-pair pure-integer instance, a compl-substituted overestimator
candidate converged the solve to −245.5 against a true −285.8, even though every ingredient
checked out in isolation: the RHS matched the model, C+D reconstructed the rows exactly, the
indices were global, and the McCormick underestimator algebra is standard. The suspicion is
that pair/dual semantics on the *row-pair* reformulation differ from the `λ_i·r_i = 0`
assumption the substitution relies on. The code it was observed in is gone, but the live
root-aggregation template still carries compl-substituted overestimator forms — certified as a
whole, never root-caused against this record. **Anyone building a new compl-substituted
candidate for row-pair models should reproduce that instance first.**

**Root separation can run hundreds of rounds without moving the bound,** and can overrun the
time limit (totals landing past a 300 s limit while the root LP itself finished inside it).
Pre-existing, and more visible once the root LP stopped consuming the whole budget.

---

## Measurement methodology

Learned the hard way. Every rule here exists because breaking it produced a false conclusion
that someone then had to withdraw.

- **Use `check/bilevel/ab_compare.py`.** It classifies per instance: both `Optimal` → compare
  objectives, and a mismatch is real; both time-limited → **no verdict**, never counted as
  agreement; status differs → investigate self-variance before blaming the
  change. Matched-budget timeout bounds/gaps are descriptive progress, not
  objective agreement. Uncontrolled timeout comparisons produced two false
  regressions in a single day. Standard performance campaigns use one feature
  run against the latest recorded baseline in the evaluation repository.
- **Build the baseline in a separate git worktree, and verify with `ldd` that each binary
  resolves its own `libhighs.so.1`.** They are shared-linked, so two binaries can silently
  share one library and the comparison then measures nothing. This has happened.
- **Internal agreement is not evidence of correctness.** Ground truth comes from an
  independent external validator (a CPLEX SOS1-KKT formulation, continuous lower level, under
  `-r lp-lp`). A sweep against it found a wrong answer that every internal check passed. Note
  also that a checking script which treats `Infeasible` as a pass will certify an unsound
  reduction as inert.
- **Before believing a quiet result from any diagnostic, prove the instrument would have
  fired had the code been wrong.** Several confident conclusions here came from instruments
  that silently never fired. The same applies to the build: a suppressed CMake configure and a
  stale binary will both report a full green test suite for code that never compiled.
- **Interpret node counts with the stopping condition.** On time-limited
  runs they measure how far the run got before its wall deadline; match
  load/budgets and do not call them a load-independent tree-size effect.
  Completed trajectories can still vary with seeds and heuristic budget caps.

---

## Deliberate parks

Real in the source, with a stated reason for leaving them.

- **Concurrency.** Non-atomic timing globals raced by parallel workers, a process-wide node-
  profile singleton, and publish-order tie-breaks on the shared incumbent. Not reachable at
  the default `-j 1`; revisit if parallel search becomes the default. (One race in this group
  *was* fixed, because it was reachable whenever the parallel greedy/PADM overlap ran.)
- **Greedy determinism.** The greedy heuristic uses wall-clock budgets rather than
  deterministic effort, so the determinism switch does not actually make it deterministic.
  Parked because it could not be demonstrated to bite: greedy does not fire on the instances
  tried, and repeated runs were bit-identical.


### Packing-response root screen (2026-10-23)

The opt-in diagonal packing policies plus strict pair-exchange root cuts
(`HBS_PACKING_STRATEGY_CUTS=1,HBS_PACKING_PRECEDENCE=1`, generic response off)
were negative on the predeclared six-instance LUNGO packing screen: pb6.dat-0,
pb6.dat-50, sento1.dat-0, sento1.dat-50, and OR5x100-0.25_{5,7}.dat-0.
Sequential same-pin control/candidate, commit fd2fdbb60, 300 seconds, jobs3,
one solver thread: both solve four, both OR instances time out, no objective
or status soundness flags. Common-solved shifted mean candidate/control is
1.9586 at shift1 and 1.8697 at shift10. All four common solves slow down.
OR_5 dual improves 18504.36 to18817.31 at the limit; OR_7 dual is almost
unchanged. This isolated bound signal does not establish a repeated gain.
A short read-only structural audit overlapped the late candidate run; retain
this screen as diagnostic and require controlled repeats for any small win.
The implementation remains default-off. Stronger aggregate exchange cuts and
a separate critical-price objective bound are distinct pending candidates.
Full records: research/lp-lp-cuts/results/native_lungo/initial-pair-analysis.json.


The stronger resource-aggregate exchange follow-up was also negative on that
same six-instance cohort with a fresh same-b8a4a7414 control (300s/jobs3/thread1,
no competing computation). Policy+pair+aggregate solves4=4; all common solves
slow down, candidate/control sgm1=1.9632,sgm10=1.8738. Aggregate delivery is
nonvacuous:80/191 rows on OR_5/_7. Their final duals change+362/-132, bothTL;
no correctness flags or gained solve. Analytic strictness beyond all diagonal
and individual-pair cuts does not establish runtime value. Individual-family
ablations/tuning remain unmeasured; retain default-off research scope. The
separate critical-price bound is positive on the single-resource KP cohort;
this negative does not apply to that whole-problem certificate.


### Vector-price root floor on four-resource OR (2026-10-23)

The bounded vector-price objective row, adapted from internal spatial-search
code bbd391e30, is positive on the separate predefined two-resource OR8
subset. Its broader experimental application to OR5x100-0.25_{5,7}.dat-0
shows no gained solve: three paired seeds, same pin0968d9027,300s/jobs3/thread1,
sequential vector-gate0/1 arms yield2TL=2TL each seed. Final dual bounds
strengthen substantially, but runtime value is unestablished. Keep higher
resource counts outside automatic activation. This is distinct from the
earlier negative diagonal-policy/pair/aggregate configurations. All outcomes
are retained in research/lp-lp-cuts/docs/NATIVE_VECTOR_PRICE_REPORT.md.

### Broad vector-price activation: full LUNGO OR census (2026-10-23)

The subsequent full35-instance OR census (one paired seed0,300s/jobs3/thread1,
same immutable0968d9027 binary/library) enables exactly one applicable price
objective row: scalar on13 and vector on22. Both arms solve31/35;25 common
solves get faster and6 slower. Despite aggregate sgm1 speedup1.759x, total
solver time including timeouts is flat (2621.24→2626.54s). The five-resource
group has sgm1 speedup0.862x, fifteen-resource0.894x, and the29-resource case
regresses9.88→108.17s. One fifteen-resource timeout has a worse final bound
and gap (0.118→0.289%); the four-resource pair again has much better bounds
but no gained solve. All70 logs are complete, one new row per enabled log,
zero correctness flags. Keep automatic vector activation restricted to the
previously validated two-resource class; no defaults changed. Full evidence:
research/lp-lp-cuts/docs/OR35_CENSUS_REPORT.md.

### Cached price candidates: positive four-resource pair, negative broad screen (2026-10-24)

Adding the cached price-search candidate through normal KKT certification
changes the four-resource result: all 6 instance/seed combinations solve
at the root in 8.19–11.36 s, versus 0/6 plain and 0/6 primal-only at 300 s.
The 30-second row-only arm solves 2/6; the earlier 10-second cut-only
negative remains valid. Same immutable 8ea4f6c07 binary/library, jobs 2,
one thread, three paired seeds; matched search fingerprints/counts.
The separate all-14 higher-resource plain/combined screen (seed 0, jobs 3,
300 s) is negative overall: 10/14 both, gaining the two four-resource cases
but losing OR30x100-0.50_10.dat-50 and _9.dat-50, both fifteen-resource.
All eight common solves are slower, sgm1 ratio 1.4295 and sgm10 1.3835.
The 29-resource case slows 9.82→39.36 s. Keep broad activation experimental.
All 52 logs, 72 known-objective preflights and 169 native tests pass their
correctness/coverage checks. No defaults changed. Full evidence:
research/lp-lp-cuts/docs/HIGHER_RESOURCE_REPORT.md.


## Fifteen-resource radial bounds and leader-only CGLP, October 2026

A complete predefined five-instance LUNGO OR screen used one immutable
3a4c263e6 executable/private-library pin, sequential configurations, seed0,
300 seconds including preparation, jobs3/thread1. Plain solved4/5. Uniform
radial and optimized weighted radial each solved5/5, but their common-solved
sgm1 candidate/plain ratios were1.0061 and1.0770, sgm10 ratios1.0077 and1.0777.
Both slowed the `_6` case. Uniform radial plus up to three certified leader
CGLP rows solved4/5, common ratios1.0432/1.0446; optimized weighted radial plus
uniform/weighted CGLP selection also solved4/5, ratios1.0855/1.0876. The
latter slowed `_9` from194.37 to279.58s. These are exploratory one-seed
measurements, with all regressions retained, not an all-family improvement.
All25 logs and all-ten-pair objective checks passed. See the
[complete comparison](../../../research/lp-lp-cuts/results/or15_continuation/screen25-report.md).

Stronger global certificates and geometric separation did not translate to
faster overall native solves. Broad activation remains off. Independent
higher-resource positives are recorded separately: compact price plus cached
primal on all six five-resource cases and a radial bound on the29-resource
case. Neither positive justifies enabling the measured fifteen-resource
configurations universally. Local-policy and objective-lifted alternatives
are distinct follow-up experiments; no runtime value is yet established.
