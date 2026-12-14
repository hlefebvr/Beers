# Consolidating the lambda bound tightenings

Status: design note. Steps 1 and 2 are implemented; see "What was built, and
what the measurements retired" at the bottom, which CORRECTS several claims
made below. Read that section before acting on the plan in this one.

Written 2026-08-02 after the full 434-instance paired ON/OFF study.

## The problem

Upper bounds on the lower-level row duals (lambda) are currently derived in
**two unrelated places, with different interfaces, different gating, and
different lifetimes**, and a third set of tightenings sits next to them with no
shared owner:

| tightening | where | interface | rounds? | flag |
|---|---|---|---|---|
| `ll_presolve` dual zeroing (C1/C2) | bilevel build (`derive_dual_facts`, facts table) | `DualColumnFacts` | one-off | `bilevel_presolve_lower_level` |
| C3 stationarity FBBT | **`HPresolve::complementarityBoundTighten`** (member-ub commit from the scratch pass) and **`HPresolve::complFreeDualUbPass`** (free duals of '=' rows, before the initial sweep); moved from the front end, internal/presolve_ownership_brief.md | hard bounds on dual members and free duals | **yes** (every tighten call; the free-dual pass once per presolve round) | `BEERS_COMPL_FBBT_ROUNDS` |
| closed form (`lambda_bound_derivation.h`) | bilevel build (`derive_dual_facts`, facts table) | `Result{bound[]}` | **one-off** | `bilevel_derived_dual_bounds` |
| structural providers (`dual_bound_provider.h`) | inside `enable_sd_exact_mode()` | `DualBoundProvider::M()` | one-off | `bilevel_sd_exact_row` |
| `complementarityBoundTighten`, probing, pair release | **inside `HPresolve::fastPresolveLoop`** | in-engine | **yes** | — |

All five write upper bounds on the same dual columns, all are tighten-only, and
nothing coordinates them.

### Removed: complementarity-aware bound-dual ubs (C3b)

Added 2026-08-09 as a sixth channel (inside C3, alternating with the generic
fixpoint), measured, and **removed 2026-08-11**.  Implementation is in git
history at `01b0ded47`; the reason it cannot work is worth keeping here.

The pass derived finite upper bounds for bound-duals whose ub the
complementarity-BLIND fixpoint necessarily leaves at `+inf`, and it fired
exactly as designed: over the 434-instance curated set it committed **601,302**
tightenings on 168 instances (up to 116k on `neos-787933_50_50`).  Every one of
them was newly finite, so `committed == derived == newly_finite` on every
instance -- the pass only ever turns `+inf` finite, never sharpens a finite ub.

It was nonetheless **inert**: geomean time ratio 0.988 / 1.004 across two full
sweeps (sign flipping), median delta exactly 0s, and identical
opt/infeas/TL splits.  The reason is structural, not statistical:

* **Every tightening is a `mu` (bound-dual), never a `lambda` (row dual).**
  Measured: `mu` ubs 4,229 -> 479,327 with the flag on, `lambda` ubs 156,105 in
  BOTH arms, with **zero** instances changing their lambda count.
* The main consumer of a finite dual ub is the **-R SD coverage gate**
  (`first_uncovered_sd_link`), which needs `vi_lam_hi_[p] < inf` -- a **row
  dual**, read from `hgs_ub(model_, num_primal_vars + p)`.  C3b never writes
  one, so the gate cannot move: `-R` was skipped on the same **154** instances
  with the flag on and off, **zero** flips either way, and the overestimator
  count was unchanged on all 270 instances where the block is built -- despite
  C3b firing on 43 of the 154 skipped ones.
* The one consumer that *did* react to the newly finite `mu` ubs was the
  bound-product-cut path, whose shifted-apex globalization pooled a
  non-globally-valid cut and produced a **wrong** `Optimal` on
  `general20-20-10-20-20-4 -X` (-197.361653272 vs the true -201.513513514;
  `bilevel_bound_product_cuts=off` or `bilevel_node_cut_globalization=off` restored it).  That failure
  did not reproduce in the 2026-08-11 sweeps under the default `-R`, nor on a
  single `-X` seed, so it may have been fixed by the later cut-sense work --
  unconfirmed, and moot once the producer is gone.

So a finite bound-dual ub is a liability rather than the "interdiction lever"
it was expected to be: the quantity it produces is not the quantity any
consumer needs, and the only consumer that noticed it was unsound.  Reviving
this idea requires deriving **row-dual** bounds, which is a different
derivation, not a different flag.

## Two derivations, one contract

The closed form and the structural providers differ in *how* they establish a
bound, not in *what* they deliver:

* **closed form** — per-row algebraic. Header is explicit: "no LPs, no
  structural fingerprint, no benchmark-family knowledge". For a singleton
  leader-coupled row, `M_r := dl_j / a`, valid because some optimal dual
  satisfies it for **every** leader assignment in the box. Guards are per-row,
  never per-family (see the inter-fire note in that header).
* **providers** — whole-instance structural fingerprint (`consensus()`),
  `certified()` then `M(row)`.

Both deliver "a valid upper bound on lambda_r over the whole tree". They should
share the `DualBoundProvider` interface, and the closed form should be another
implementation of it. There is no reason for it to sit in a separate file with
a bespoke return type.

## The gap this closes

`enable_sd_exact_mode()` gates in this order:

```
bilevel_sd_exact_row != 0
leader_binarization_certified()          <- can the leader be binarized?
zero_sum_interdiction_certificate().ok   <- is it zero-sum?
provider->certified()                    <- IS THERE A VALID LAMBDA BOUND?
build_sd_row_spec(...).ok                <- can we describe the whole LL?
    -> add_exact_sd_row() applies the bound
```

(State of 2026-12-10: `add_exact_sd_row` and `build_sd_row_spec` are gone.
The exact rows have one builder, `enable_sd_exact_mode`; the reachability
bound is a registered source of the oracle with the scope "binary linking
columns", and the builder is its only consumer. The text below is the
state this note was written against.)

The bound is applied **only inside `add_exact_sd_row`**. An instance that
certifies a provider bound but then fails binarization, zero-sum, or
spec-completeness **discards a valid bound**. Under a unified interface it
would not.

Unknown, and worth measuring before assuming it matters: how many instances
certify a provider and then fail one of the other gates. If zero, this part of
the refactor is cosmetic.

## The constraint that actually shapes the design

These tightenings run at build time **not because they cannot iterate, but
because their consumers snapshot bounds at build time**. From the call site of
`derive_and_apply_lambda_bounds()`:

> Applied here, before `setup_separation_model()` mirrors the dual bounds and
> before any McCormick/OBBT/SD machinery reads them, so every consumer sees
> them.

The separation model, the McCormick envelopes, the lambda-OBBT skip and
`sd_exact`'s `M` all read during construction. HPresolve runs afterwards.

### There is no bound sync today

`presolve_sep_model()` (default on; since removed with the separation models) presolves each separation
model **independently**, from whatever bounds it was built with, and builds an
affine map so `optimize_over` can push objectives onto the reduced columns.
Nothing propagates the MAIN model's post-presolve bound tightening into the
separation models. They are frozen at their build-time bounds.

### SEQUENCING HAZARD -- sync is a prerequisite, not an extra

Moving a currently-one-off tightening into `fastPresolveLoop` **without** a sync
step is a strict REGRESSION for every build-time consumer. The closed form runs
today *before* `setup_separation_model()` mirrors the duals; move it into the
loop and the mirror is taken from the pre-closed-form state instead. On the 80
gated instances that is not marginal -- those are precisely the rows where the
closed form supplies a finite `M` and the lambda-OBBT LP returns UNBOUNDED, so
the mirrored bound would go from finite to `+inf`.

Two ways out, not equivalent:

* **Run it in both places.** The derivation is cheap (no LPs) and tighten-only,
  so a build-time run plus a loop run is idempotent and safe. Strict
  non-regression -- but consumers still see only the build-time result, so it
  captures none of the loop's extra tightening.
* **Sync after presolve.** The only version that delivers the gain.

**Therefore: build the sync step FIRST, then move tightenings into the loop.**
Reversing that order regresses the separation models.

### What the sync should cover

Split by risk, because the two halves are not alike:

* **Safe -- refresh what is a bound.** The separation models are separate
  objects used only for cut generation; re-mirroring their dual bounds (or
  rebuilding them) after presolve cannot affect the main model's reductions.
  `sd_exact`'s `hgs_ub(model_, h_col, Mv)` is likewise just a column bound.
  The remap infrastructure already exists for this class of thing -- see
  `39ba70e8f` (product triples), `05ef5b30e` (capacity-bound links),
  `6aeb871cc` (complementarity pairs), all remapped through presolve.
* **Risky -- do NOT move rows.** `sd_exact`'s static McCormick rows live in
  `model_`, which presolve operates on. Adding them after presolve means
  presolve reduced a WEAKER model, and a reduction that preserves an optimum of
  the weaker model need not preserve one of the tighter model -- presolve may
  have fixed a variable on reasoning the added rows invalidate. That is the
  same class of trap as the dual-reduction bugs fixed in c2dfe2e4b/eb858a0fe
  and needs a real soundness argument, not just remapping.

So the ordering is: **(1) sync bounds post-presolve, (2) then iterate.** Not
the reverse.

## Should the closed form move into `HPresolve::fastPresolveLoop`?

Arguments for, which are stronger than they first appear:

* It is a per-row algebraic rule -- exactly the shape of what that loop already
  runs.
* Precedent exists: `complementarityBoundTighten` is bilevel-aware, lives in
  the loop, and has a dedicated `complTightenProgress` flag with a written
  rationale for alternating with the generic passes.
* **Two of its five guards are bound-dependent** -- `rhs_eff_r >= 0` over the
  leader box, and `lb_j == 0`. Presolve tightening the leader box or fixing
  `lb_j` can flip a declined row into a qualifying one, so later rounds could
  fire on **more** rows. Frozen at build time, that can never happen.

Arguments against:

* The guards reference the LL/UL split, stationarity-row identity, `dl` in the
  maximize convention, and leader-coupling. `HPresolve` sees a flat MIP plus
  `bilevel_.pairs`.
* The validity proof is stated over the KKT system **as built** ("no other
  stationarity constraint mentions lambda_r"). After substitution or row
  merging that premise must be re-established, not assumed.
* Empirically, that loop is where the OR30x100 collapse happened: root probing
  pulled lambda from ~499 to ~0.78 (multi-round tightening), then pinned 99 mu
  columns to zero and the instance stopped closing. Adding a bound source there
  needs a paired measurement, not just a soundness argument.

**Recommendation:** move it in, but only with per-round guard re-checks against
the current model -- never trusting build-time premises -- and measure paired.
The structural providers stay one-off: they certify against a whole-instance
fingerprint that reductions do not improve.

## Flag semantics after the refactor

(State of 2026-12-10: the override below was built and is removed again.
`bilevel_derived_dual_bounds=off` switches the closed form off for every
model; the reachability bound stays a source of the oracle, handed out to
the exact strong-duality builder only, so the rows are built from it alone
where it suffices.)

`bilevel_derived_dual_bounds=off` currently disables the closed form and, by accident of
call order rather than by design, leaves `sd_exact`'s provider bound intact
(`add_exact_sd_row` applies its own `M`). That accident is the correct
behaviour and should be made explicit:

* **Mandatory tightening** -- any bound a consumer's validity or tightness
  depends on. `sd_exact` binarizes the leader and McCormicks `lambda * x`;
  `M` is a big-M there and smaller is *strictly* better with no downside,
  because `sd_exact` leaves `compl_pairs_` / `compl_row_pairs_` **empty**
  (`add_complementarity_pairs` returns early on `sd_exact_mode_`), so the
  harm channel measured below does not exist on those instances. Never
  suppressed by the flag.
* **Discretionary tightening** -- instances with live complementarity pairs,
  where the bound is a genuine two-sided trade. This is what the flag governs.

## Why "discretionary": the measured trade

Full 434-instance paired study, same binary, `-r lp-lp -V -t 600 -j 1`:

| | opt | infeas | TL | other | solved | common-geo | common-sgeo |
|---|---|---|---|---|---|---|---|
| OFF | 258 | 51 | 107 | 18 | **309** | 1.85 | 6.41 |
| ON | 253 | 51 | 112 | 18 | 304 | 1.68 | 6.21 |

10 instances OFF solves and ON does not; 5 the reverse. Objective checks clean
(0 disagreements, 0 primal-beats-proven-dual).

Among instances both solve, 82-87% are neutral, but the tails are large and
asymmetric: 29 helped >=1.25x (best 292.8x on interKP-200-100-1-4), 11 hurt
(worst 12.9x). The noise floor is +-27% -- 225 of 235 non-gated instances have
**bit-identical node counts** between the two runs -- so only the >=2x buckets
carry signal.

**No a-priori predictor of the sign exists.** Established, not merely
unfound: 13 collision classes have byte-identical derived-bound vectors and 11
are label-mixed. `interKP-300-100-3-1` (solve WIN) and `-3-2`/`-3-3` (solve
LOSSES) differ in **exactly two RHS numbers**. Leave-one-family-out on 48
features gives recall 5/10 at precision 0.15, worse than firing on the whole
gated set.

A structural gate does exist at family scale: `derived == coupled_rows > 0`
fires on 80/434 instances with **100% recall on the solve-losses** and 12.5%
precision, computable offline from the model. Its complement is verified inert.

Mechanisms falsified with controls, so nobody re-treads them: cut-family
effects (disabling BPC or the lambda-tilt changes nothing systematic; mode 3 --
consumers fed, no column bound -- removes losses **and** gains together), pair
loss, redcost tightening, presolve structural reductions, cut dynamism,
restart-driven pair loss, the globalize kill-switch, root-lift, bound
attainment (runs backwards), candidate-ranking scale sensitivity (normalising
made things worse), box inflation for the cut (measured worse), and cut
degradation itself -- helped instances degrade **more** (median ON/OFF cut
score 0.345) than hurt ones (0.830).

What survives: the column bound moves the LP vertex, which simultaneously
tightens the relaxation and shifts the apex of the complementarity intersection
cuts. The two cannot be separated -- a cut is only useful if it cuts off the
*current* LP point, so cuts derived at a differently-bounded vertex would not
bind.

## Proposed work, in order

1. **Refactor, behaviour-preserving.** One `DualBoundProvider` interface; the
   closed form becomes an implementation. Single entry point, min over
   certified sources, tighten-only. Mandatory vs discretionary made explicit.
2. **Post-presolve bound sync.** PREREQUISITE for anything in (5). Refresh the
   separation models' dual bounds (and any other refreshable consumer) from the
   main model's post-presolve state. Without this, moving tightenings into the
   loop regresses them. Bounds only -- never relocate model rows.
2b. **Build-time fixpoint.** Iterate the phase to convergence before consumers
   read, which fixed C3 being one-shot.  Superseded: C3 now runs inside
   HPresolve's tighten loop and re-derives on every call.
3. **Decline-reason census.** Of the rows the closed form declines, how many
   fail on the two bound-dependent guards versus the three static ones? Sizes
   the gain from (2) and from moving into the presolve loop; if declines are
   overwhelmingly static, both are moot.
4. **Coverage extension, measured separately.** Apply certified provider bounds
   even when `sd_exact`'s other gates fail. Paired 434 run -- more bounds is
   *not* automatically better, per the trade above.
5. **Optional: closed form into `fastPresolveLoop`** with per-round guard
   re-checks. Paired measurement required.  STAYS PARKED after the
   presolve-ownership rework, which moved C3 but deliberately not this: the
   closed form is a FOLLOWER-STRUCTURE certificate (singleton leader-coupled
   row, sign guards, free-dual guard, lb_j == 0, rhs over the leader box) whose
   value dl_j/a is box-independent and only REPRESENTATIVE-valid, and C1.d's
   absorption decision is keyed on exactly that validity class (the facts
   table's stamp).  Moving it would re-derive a follower certificate against a
   transformed system for no tighter value.

## Open, not addressed here

* Whether the phase should re-run at **restarts**. HPresolve does; the bilevel
  derivation does not. Restarts are where the OR30x100 damage landed, so the
  default should stay build-time-only until measured.
* (settled) Whether C3 duplicated HPresolve's FBBT: it now IS HPresolve's
  scratch FBBT, committing on dual members (tighten call) and on the free
  duals of '=' rows (complFreeDualUbPass, before the initial sweep).
* 18 instances per run are SIGKILLed at 720s (600s limit + grace) and yield no
  result at all, not even a dual bound. 17 are common to both arms, so this is
  not a lambda effect. Pre-existing, unfixed, separate defect.

---

## What was built, and what the measurements retired

Implemented 2026-08-02. This section overrides anything above it.

### Built

**(1) One interface.** `core/lambda_bound_oracle.hpp`. The closed form is now
a `DualBoundProvider` (`ClosedFormLambdaProvider`); `LambdaBoundOracle` is the
single entry point, min over every certified source, tighten-only. Mandatory
vs discretionary is explicit: `sd_exact_gates_pass()` overrides
`bilevel_derived_dual_bounds=off` where the structural certificate chain fires, since
`sd_exact` uses `M` as a McCormick big-M coefficient and leaves
`compl_pairs_` empty, so the measured harm channel does not exist there.
`add_exact_sd_row`'s COLUMN bound now comes from the oracle; its McCormick
COEFFICIENT deliberately does not (that number is part of the row, and the
envelope's exactness argument is stated for the M it was built with).
Behaviour-identical at default, measured on 36 instances.
(2026-12-10: the override is removed. The exact rows keep the pairs, so
the reason for it, no harm channel without pairs, no longer holds, and
`bilevel_derived_dual_bounds=off` switches the closed form off for every
model.)

That is the ONLY thing that shipped. Item (2) below was built, measured, and
parked; items (3)-(5) of the proposed work were not built at all.

### Built, measured, and PARKED: the loop run

`HPresolve::lambdaDerivedTighten`, called from `fastPresolveLoop`, rules
travelling on `HighsLp::bilevel_.lambda_derived`, both bound-dependent guards
re-evaluated from live bounds every round. ADDED alongside the build-time run,
never moved -- non-regressing by construction.

It is not on this branch. It is preserved under the tag
`parked/lambda-presolve-loop` (`ee2622ce5` builds the pass, `dc2de0e0b` adds
the three-way census, the single guard body and the opt-in gate); recover it
with `git checkout -b <name> parked/lambda-presolve-loop`. Three independent
findings killed it; any of them alone is sufficient.

**(a) The opportunity does not exist.** A three-way split of the `d_box`
decline counter, over the 109 rule-carrying instances (per-instance maxima
across rounds):

| blocker | rules | instances |
|---|---|---|
| dual or follower column gone | 595 | many |
| leader column SUBSTITUTED out | 182 | 2 |
| `rhs_eff < 0` (box closed, still too wide) | 52 | 7 |
| leader column left only by FIXING | 3 | 1 |
| genuinely INFINITE bound | 8 | 2 |

The split matters because `d_box` originally conflated "leader column deleted"
with "leader column unbounded on the needed side", and fixing a column is the
LIMIT CASE of tightening its box -- zero width, maximal shrink of
`max C_r.x`, exactly the state where guard 5 is most likely to pass, and
exactly the state the code discarded. So the payoff was anti-correlated with
the recording. Once separated: fixings are 3 rules on one instance. Folding
`a_c * v` into `rhs` instead of dropping the rule was simulated rather than
inferred, and would commit those same 3 rules. Substituted cases are not
recoverable by folding -- the remaining entries no longer span `C_r`, so
summing them under-estimates `max C_r.x` and would pass guard 5 unsoundly.

**(b) The rules do not survive a restart.** `performRestart()` replaces
`presolvedModel` with the B&B LP relaxation, which clears `bilevel_` wholesale,
and restores only `pairs` and `row_pairs`. The pass is dead after the first
restart regardless of what it would otherwise find.

**(c) It is not free.** `lambdaDerivedTighten` ends in `checkLimits`, which
polls the time limit; the poll plus the pass's own wall time perturbs how far
presolve gets. `interKP-200-100-3-1` (`-t 60 -j 1`, same binary, same proven
optimum 1287.80610022): **15387 nodes in 4/4 runs with the pass off**, versus
15387/15387/15971/15387 and an earlier 16633 x3 with it on. Up to +8% search
for nothing.

### A latent unit hazard, found while checking (c)

`scaleMIP` does NOT only scale rows. Its second loop calls `transformColumn`
on every CONTINUOUS column, and `transformColumn` rescales the column bounds:

    // replace column x by x = scale * x' + constant
    // scale > 0 --> (lb - constant) / scale <= x' <= (ub - constant) / scale

In `-r lp-lp`, `relax_all_vars()` makes every primal column continuous. A rule
column is transformed on **81 of 106** rule-carrying instances, at scales from
**4 to 1024**. Any consumer that mixes pre-presolve constants (`m = dl_j / a`,
`rhs = b_r`) with live column bounds is therefore mixing units.

It never bit, but only by an accident of ordering: `scaleMIP` runs once from
`presolveReturn`, after the last `fastPresolveLoop`, and (b) means nothing
reads the rescaled bounds afterward. Three other `transformColumn` call sites
fire mid-loop, two of them with a NONZERO constant, which shifts the variable
and invalidates the stored `rhs` as well as the coefficients. Reachability was
established with a temporary kill-switch, not by reasoning. Anything that
revives the parked pass must re-establish this guard first.

### Retired by measurement

**The decline-reason census (item 3 above) is answered: declines are
overwhelmingly STATIC, so item 5 is nearly moot.** Over all 434 curated
instances, 109 have any candidate row, only **12** have `candidates >
derived` (i.e. any row a tighter box could add at all), and presolve closes
the box enough on only **2** (`neos-4722843-widden_{0_100,50_50}`, 4 bounds
each). On those two, root dual bound and root LP iteration count are
bit-identical with and without the pass.

**The SEQUENCING HAZARD section is wrong for the default configuration, and
the "sync must come first" ordering with it.** It assumed consumers snapshot
bounds and never re-read them. `HighsSdProjectedCuts` re-reads the LIVE
domain box on every separation call and intersects it with the template's
static bounds by plain min/max (`HighsSdProjectedCuts.cpp:641-652` for the u
corner, `:577-598` for the expr corner). A hard column bound committed inside
presolve therefore reaches the separator through the domain automatically --
no sync step, no template refresh. That is why (2) could be added without
(2)-the-prerequisite, and why moving a tightening into the loop is only a
regression for the consumers that genuinely freeze (the separation models'
mirrored dual bounds, which feed the OBBT LPs).

**A post-presolve payload refresh of the SD template is a provable no-op, and
was NOT built.** The proposed refresh computes, for `u_ub`, the post-presolve
bound on `u_col` mapped through `u_scale`/`u_shift`; the separator already
computes exactly that expression at `:639-650` before taking the min with
`u_ub`. For `expr_lb/ub` it computes the interval of the column-list form
over post-presolve column bounds plus `expr_shift`; the separator already
computes exactly that at `:577-595`. Both are identities, not empirical
claims, and at NODES the separator uses local bounds, which are strictly
tighter. The only zero-LP source that would NOT be dominated is presolve's
*implied* column bounds (`implColLower/Upper`), which are never committed as
hard bounds -- but they are deliberately not recorded for complementarity
members, which is exactly what the lambda columns are. Unexplored for the
leader columns of the expr forms; that is a real candidate, with its own
soundness question, not a refresh.

**Consequently the build-time bound COMPUTATION cannot be removed.** The
`optimize_over` calls in `setup_lazy_sd_projected` (reached only with the
lazy SD sweep switched on) and in `register_product_triples(tight_cix=true)`
produce LP-optimal bounds over the whole HPR / dual-feasibility relaxation,
strictly tighter than any interval evaluation. Nothing reproduces them
without LPs, so removing them would be a regression on those paths --
including the ~80 instances where the closed form is the only finite source
of `M`.

### Two contract questions, answered by inspection

* **How the separator combines static `u_lb/u_ub` with the refiner.** Purely
  by max/min into one box, after the domain box has been mapped into ORIGINAL
  lambda space (sign-swapped for `u_scale < 0` at `:643-645`). No selection,
  no averaging: `ulo = max(domain_lo, u_lb, refiner.uLb)`, `uhi =
  min(domain_hi, u_ub, refiner.uUb)`. A tighter static bound composes safely
  and monotonically. The one real constraint is that a static bound must be
  valid for the MODEL, not merely "some optimal dual satisfies it" -- which
  holds here only because `derive_and_apply_lambda_bounds` also commits it as
  a hard column bound.
* **`expr_shift` semantics.** Exactly as the header claims.
  `remapSdTemplate` sets it to `sum_k val[k] * amap.constant_k`, so
  `original = presolved form + shift`. The consumer applies it consistently to
  the box, the point value and the assembled cut constant. (The row-carried
  mode that accumulated the same identity through `sdCarrierShift` is deleted.)

### Open, and deliberately not attempted

Moving template CONSTRUCTION past presolve. `postSolveStack` is anchored ONCE
to the ORIGINAL model (`HighsMipSolverData::init()` calls
`initializeIndexMaps(numRow, numCol)` before any presolve, and captures
`orig_model_` there), and `remapSdTemplate` always transforms FROM
`orig_model_->bilevel_.sd_template` through that cumulative stack, at the root
and at every restart. A template built in root-presolved space would be fed to
`buildAffinePrimalMap` as if its columns were ORIGINAL columns, addressing
unrelated columns at the first restart. It would need its own map anchored at
the root-presolved model, plus a source for the base form (built from
`data_.dl`, `data_.b` and LL var bounds, all reformulation-space). Not a
relocation -- a second mapping layer.

---

# Migrated from source comments (2026-08-14)

# Staged: lambda bound tightening (from source comments)

## Closed-form singleton bound: the proof (from lambda_bound_derivation.h, file header)

THE ARGUMENT. Let row r be leader-coupled with D_r = {(j, a)}, a > 0, sense
'<='. Suppose some optimal dual has lambda_r > dl_j / a. Then
a\*lambda_r > dl_j, so stationarity for j forces
lambda_lb_j >= a\*lambda_r - dl_j > 0 PROVIDED every other term on the left is
>= 0 -- that is, provided dl_j >= 0 and every other row containing j has
D_r'j >= 0. Now lower lambda_r to dl_j / a and lower lambda_lb_j by
a\*delta: stationarity for j is preserved, lambda_lb_j stays >= 0, and no
other stationarity constraint mentions lambda_r (the row is a singleton).
The dual objective changes by

    -rhs_eff_r * delta  +  lb_j * a * delta

where rhs_eff_r = b_r - C_r . x. With lb_j = 0 and rhs_eff_r >= 0 that is
<= 0, so the modified solution is feasible and no worse -- still optimal.
Hence SOME optimal dual satisfies lambda_r <= M_r := dl_j / a for EVERY
leader assignment x in the box, which is exactly the property needed to
impose M_r as a hard column bound over the whole branch-and-bound tree: no
(x, y) loses its KKT certificate, so no bilevel-feasible point is cut off.
Complementary slackness is not an obstacle -- it holds for every optimal
dual paired with an optimal primal, including the modified one.

## Why the guards are not optional: trap families (from lambda_bound_derivation.h, file header)

Each guard is load-bearing, and well-known families are traps that violate
exactly one of them (measured):

- singleton (|D_r| == 1): otherwise lambda_r sits in several stationarity
  constraints and lowering it breaks a sibling's. (bcpins' rows are arity-2
  -- no closed form, only Slater.)
- every OTHER row containing j has D_r'j >= 0: inter-fire's a_v appears at
  -1 in the gate rows, so the forcing step fails. It is a singleton row and
  the rule still must NOT fire -- that family needs the reachability bound
  instead.
- dl_j >= 0: assignment-interdiction has dl in [-19, -1].
- rhs_eff_r >= 0 over the whole leader box, and lb_j == 0: otherwise the
  objective step can go the wrong way (generalized-interdiction's big-M
  rows).

NOTE ON PARTIAL FIRING. Declining a FAMILY is not the same as declining
every row in it. On inter-fire the rule fires on exactly the isolated
single-node components -- those a_v sit in no gate row, so they have no
negative coefficient and the argument does apply -- and it yields
M_v = dl_v = 1, which is precisely what the reachability bound |R(v)| gives
for a singleton component. The earlier negative control failed because it
capped ALL 24 coupled rows at dl_j/a; guarded, it caps only the 3 that
qualify. Per-row guards, not per-family verdicts.

## Validation (from lambda_bound_derivation.h, file header)

Validated by random-leader sampling against the follower primal (see the
probe methodology in beers/check/TestSdBound.cpp): the rule fires and is
TIGHT on multidimensional-knapsack (halving M breaks 9 of 10 samples), fires
on knapsack-interdiction kp / inter-kp / cclw, and correctly DECLINES on
inter-fire, assignment-interdiction and generalized-interdiction.

## Oracle unification history + the bilevel_derived_dual_bounds trade (from lambda_bound_oracle.hpp, file header)

Before this header the two derivations lived apart: the closed form
(lambda_bound_derivation.h) returned a bespoke `Result{bound[]}` and was
consumed by derive_and_apply_lambda_bounds(); the structural providers
(dual_bound_provider.h) spoke `DualBoundProvider` and were consumed only
inside enable_sd_exact_mode(). They establish a bound by different means but
deliver the same contract, so they belong behind one interface.

bilevel_derived_dual_bounds governs a genuine two-sided trade: on the 434-instance
paired study, bounds ON solved 304 vs OFF 309 -- hence DISCRETIONARY. Where
the structural certificate chain fires, sd_exact binarizes the leader and
McCormicks lambda\*x with M as the big-M COEFFICIENT: a looser M there is
strictly worse and has no harm channel, because add_complementarity_pairs()
returns early on sd_exact_mode_ and leaves compl_pairs_ empty. So on those
instances the closed form is MANDATORY and the flag must not suppress it;
KktReformulation::sd_exact_gates_pass() implemented that override until
2026-12-10; with the pairs kept next to the exact rows the flag is
discretionary everywhere.

## Oracle validity note (from lambda_bound_oracle.hpp, LambdaBoundOracle)

Validity is each source's own claim: the eager CapacityBoundProvider
(removed 2026-10-25) registered OPTIMALITY-VALID, NOT GLOBALLY
VALID bounds here, and a consumer that needs global validity must qualify the
sources itself. Registration
order is irrelevant (min is commutative), which is what lets the closed form
register during build_model() and a structural provider register later
inside enable_sd_exact_mode() without any ordering contract between them.
# Staged from kkt_reformulation.h -> lambda_bound_tightening.md

## Closed-form lambda bound makes the OBBT LP redundant (from kkt_reformulation.h, derived_lambda_ub; accessor deleted 2026-12-10)

The closed-form derivation lives in lambda_bound_derivation.h, together with why each guard is load-bearing: inter-fire, assignment-interdiction and generalized-interdiction each violate exactly one guard and are correctly declined.

Where derived_lambda_ub() >= 0, the lambda-OBBT LP (max lambda_r over the dual-feasibility relaxation) is REDUNDANT: measured across every family where the rule fires -- multidimensional-knapsack 100/100, knapsack-interdiction kp 100/100, inter-kp 10/10, cclw 35/35, inter-fire 3/3 -- that LP comes back UNBOUNDED on the raw polytope, so it can never be tighter. Once the derived bound is committed to model_ and mirrored into sep_dual_model_, the same LP would merely rediscover the number already held, at one full solve per row. So the call sites took this value and skipped, per row, never per family: OBBT still ran wherever the rule declined. The OBBT LP is deleted, and with it (2026-12-10) the accessor, which had no caller left: the strong-duality corners and the exact rows read the dual column box and the oracle directly (`KktReformulation::sd_dual_box`).

Two sources fed the accessor, and both are needed -- neither dominates; `sd_dual_box` takes the minimum of the same two:

- The oracle knows every certified mechanism, including a structural provider that registers late (enable_sd_exact_mode runs AFTER derive_and_apply_lambda_bounds). It does NOT know what the model already proves by other means.
- The live column ub is the EFFECTIVE bound: the accumulated min of every mechanism that COMMITTED, so where ll_presolve's dual-side zeroing or the FBBT commit was stronger (a dead row pins the ub to 0) it holds that smaller value. It does not reflect a source that registered without committing -- exactly the window where a certified provider is followed by `!spec.ok`.

## Slater "exists" bounds: valid but off by default (from kkt_reformulation.h, compute_slater_dual_bounds; pipeline removed 2026-10-25)

**Status 2026-09-11: DISABLED, not merely opt-in.** The switch was
deleted and `exists_enabled` is now a hardwired `false`. The derivation code is
kept (it is the expensive part to re-derive) but nothing reaches it: the knob's
stated consumer below is `-R`, and `-R` no longer exists. Re-enabling means
flipping that constant and supplying a consumer.

The interdiction-type exists-bounds (formerly switched on by an environment variable) are valid -- gen-10-4 converges to the exact optimum with them -- and close the coverage gap to 80/80 interdiction duals (magnitudes ~1e5-1.6e6). But they SLOW the complementarity B&B 3-6x: tighter dual boxes make propagation force duals positive more often -> more violated pairs -> more branching. Their intended consumer is the VI/McCormick machinery (-R), which needs finite dual bounds, not the plain B&B. Hence opt-in.
