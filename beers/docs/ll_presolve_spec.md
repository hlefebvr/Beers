# Lower-Level Presolve — Design & Soundness Spec

Branch: `ll-presolve`. Status: spec (implementation follows this document).

## 0. Scope and evidence base

Model-level presolve of the *bilevel instance* before the KKT reformulation,
plus two reformulation-level companions. Evidence from the certificate-ceiling
sweep (`bilevel-solvers/scripts/ll_presolve_sweep_prototype.py`, LP-grade
certificates, 3 BOBILib sets):

- Regime-1 certificates (follower rows + variable boxes only) capture **all**
  observed reductions; regime-2 (leader rows added) contributed **zero**
  additional certificates on every instance measured. We therefore build
  regime 1 only. No leader-row-derived facts are ever imported into the
  follower problem (paper Fig. 1 catch; Kleinert/Manns/Schmidt/Weninger,
  EJCO 2021, doi 10.1016/j.ejco.2021.100020).
- Yields: `xuLarge*` ≈ 500 duality fixings/instance (~1/3 of bound pairs);
  `general*` 27/30 instances with dead rows + elastic bound releases + λ pins;
  tree/rndgraph/K/interdiction: clean zero (do not expect firing there).

### Why not stock HPresolve as the oracle (descoped, future work)

The natural "build a standalone LL LP, run HPresolve, read back reductions"
architecture is blocked today by two facts: (i) `HighsPostsolveStack`
reduction records are private — callers can only `undo()`, not enumerate
"col fixed at value / row deleted"; (ii) the always-on rule block
(`kPresolveRuleSingletonRow`, `kPresolveRuleDominatedCol`, …, all before
`kPresolveRuleFirstAllowOff`) cannot be disabled via `presolve_rule_off`,
and column protection exists only via complementarity membership — marking
x-columns as fake pair members flips `hasComplementarity()` and disables all
dual reductions, killing duality fixing itself. Until the stack gains a read
API and a `colProtected` mechanism, the rules below are implemented directly
(they are small; every certificate is explicit).

## 1. Placement and application style

**No structural shrinking of `InstanceData`.** Reductions are applied by
*bound pinning* and *pair-registration skipping* (the style of the old
`feat-lower-level-presolve` branch, which required zero postsolve):

- Fixed follower variable `y_j := v` — pin `lb_j = ub_j = v` in
  `data_.primal_vars` before `ModelBuilder::hpr` builds columns. The column
  still exists; HiGHS's own presolve removes it internally with its own
  postsolve; every downstream index formula stays valid; the reported
  solution contains the value directly. Its bound pair(s) are not registered:
  fix the corresponding dual columns' ub to 0 after `dual_lower_level`
  (the existing `ub <= 1e-8` guard in `add_complementarity_pairs`
  then skips registration).
- Dead LL row (never binding) — fix its λ column ub to 0 after
  `dual_lower_level`; the row pair is skipped by the same guard. The primal
  row remains in the LP (harmless; internal presolve may drop it as
  redundant on its own).
- Pinned-active LL row (elastic chain) — flip the row's sense to equality in
  `data_.constraint_sense` before `hpr`; equality LL rows get free duals and
  no row pair (existing behaviour in `add_complementarity_pairs`).

Rationale: the recon showed every downstream consumer (solution handler,
checker, pair indexing) derives offsets from `data_` sizes and the
`ll_var_with_lb/ub_idxs` lists; structural shrinking would require touching
all of them plus a re-expansion pass. Bound pinning delivers the same Δk
(pairs not registered = branching dimensions removed) at ~zero risk.

## 2. Component C1 — `LLPresolve` (new: `beers/core/ll_presolve.h`)

Runs at the top of `KktReformulation::build_model()` on `data_` +
`primal_vars`, before `hpr`. Env gate `bilevel_presolve_lower_level` (default **on**;
`bilevel_presolve_lower_level=off` disables; sub-gates `bilevel_ll_duality_fixing`,
`bilevel_ll_dead_rows`, `bilevel_ll_elastic_chain` for A/B).

**Rule order matters**: fixings shrink the boxes the FBBT uses.

### C1.a Duality fixing (paper Thm 2)

For follower var `y_j`: let `d_j` be its LL objective coefficient and
consider its coefficients in all LL inequality rows, **normalized to
≤-form** (a `>=` row contributes `-D_ij`). Skip if `y_j` touches any LL
equality row.

- `d_j > eps` (min-sense) and all ≤-form coefficients ≥ 0 and `lb_j` finite
  → fix `y_j := lb_j`.
- `d_j < -eps` and all ≤-form coefficients ≤ 0 and `ub_j` finite
  → fix `y_j := ub_j`.
- **`|d_j| <= eps`: never fix** (optimistic-tie catch — the leader may prefer
  a non-bound optimum; paper §3.4).

**Sense trap (the #1 historical bug, wrong optimum on T1-6-2 in the old
branch):** the rule above assumes the follower *minimizes* `dl`. The
implementer MUST verify the fork's convention in `instance_loader` /
`model_builder` (the stationarity RHS structure suggests minimize, but this
must be pinned by a unit test, not assumed). If the internal convention
maximizes, both sign conditions flip.

Certificate: uses only `dl` and LL-row columns of `y_j` → parametrically
valid for every x. Delta k: −1 or −2 bound pairs per fixing.

### C1.b Fixpoint FBBT + dead rows + elastic releases

One shared **fixpoint** interval propagation over the *LL rows only*, with
variable boxes = leader bounds (integrality relaxed to its box — a
relaxation, so certificates remain sound in both `lp-lp` and `mip-lp`) and
follower bounds (post C1.a pinning). Scratch arrays only; **the model's
follower bounds are never tightened** (a derived y-bound is parametrically
valid and could per paper Obs. 2 even be moved, but committing it would
change follower data consumed by greedy/fathoming/PADM — out of scope; the
scratch bounds serve only as certificates).

The fixpoint is essential: single-round interval arithmetic over raw boxes
provably misses the `general*` reductions (dense-row activities become
finite only after y-ubs propagate in from the `inter` rows). Iterate to
fixpoint with a round cap (default 10) and a work limit.

Deductions, per LL inequality row `r` (≤-form, rhs `b_r`, activity bounds
`[act_lo, act_hi]` from the scratch boxes):

1. **Dead row**: `act_hi < b_r − eps` → row can never bind → `λ_r := 0`,
   row pair skipped. (Safe computable case of paper Thm 3.)
2. **Forced row**: `act_lo > b_r − eps` (with feasibility ⇒ activity = b_r)
   → row always binds → flip sense to equality (free dual, no pair).

Per follower bound (`y_j`, lb side; ub symmetric):

3. **Bound release**: scratch `lb'_j > lb_j + eps` → the bound can never be
   active → `μ^lb_j := 0`, bound pair skipped. (Bound is NOT moved or
   tightened — release only.)

### C1.c Elastic chain (λ pinning; the `general*` mechanism)

After C1.b, build the *stationarity system* from data (λ per LL inequality
row, μ per finite follower bound, all ≥ 0 after sense normalization;
equalities `±D^T λ ∓ μ^lb ± μ^ub = ±d` per the fork's exact stationarity
convention — implementer verifies against `dual_lower_level`). Run interval
FBBT to fixpoint with the C1.b releases applied (`μ := 0`, dead `λ := 0`):

- λ with `ub == lb` (pinned, e.g. the elastic doubleton `λ + μ = d_pen` with
  `μ := 0` → `λ := d_pen`): if pinned **> 0**, its row binds at every KKT
  point → flip that row to equality in `data_` (releases the row pair).
  If pinned at 0 → same as dead row.

Certificate note: this chain is regime-1-sound because every input fact
(release, dead row) was follower-only certified; the stationarity system is
follower data by construction.

### C1.e Empty-D rows (`bilevel_ll_empty_d_rows`, 2026-09-11)

NAMING NOTE: the source calls the dominated-bounds rule **C1.d** (it postdates
this section's "C1.d Records & stats" heading, which was never renamed), so
the empty-D rule is **C1.e** everywhere in code, report and
`solver_options.md`.

A lower-level row `p` whose follower block is empty — `D_p == 0`, i.e. the row
reads `C_p x <=/= b_p` and constrains the leader only — has a provably
removable multiplier. Detection is **purely structural** (`view.D[r].empty()`
in `build_ll_structure`): no FBBT, no tolerance, no fixpoint, no LP. The
commit is `λ_p := [0, 0]` in `apply_dual_side`, alongside the dead rows.

Certificate (three independent facts):

1. `λ_p` occurs in **no** stationarity row: its coefficient in column `j` is
   `-D_pj`, which is 0 for every `j` (`ll_stationarity_constraints` scatters
   exactly `data.D`). Pinning it therefore cannot make stationarity
   unsatisfiable.
2. Its contribution to the strong-duality row is identically zero: the base
   form carries `-b_p*λ_p` and the SD link carries `z_p = λ_p*(C_p x)`,
   together `λ_p*(C_p x - b_p) = -λ_p*s_p`, which complementarity forces to 0
   for an inequality row and which vanishes identically for an equality row
   (`s_p == 0` there).
3. In the follower's dual objective the term is `λ_p*(b_p - C_p x) =
   λ_p*s_p >= 0` for an inequality (primal feasibility of the row gives
   `s_p >= 0`, the sign constraint gives `λ_p >= 0`), and identically 0 for an
   equality. Zeroing it therefore weakly **improves** the minimised dual
   objective while preserving dual feasibility.

Follower optimality is certified by the EXISTENCE of a valid multiplier
vector, so from any KKT multiplier vector we reach another one with `λ_p = 0`
and the SAME `(x, y)`: no bilevel-feasible point is discarded.

Two things the rule must get right:

- **BOTH bounds**, not just the ub. An LL equality row's dual column is FREE
  (`ll_dual_variables_for_primal_constraints`), so a ub-only commit would
  leave `[-inf, 0]` — an assertion `λ_p <= 0` that the certificate does not
  make, and which would not trip `add_complementarity_pairs`' `ub <= 1e-8`
  guard in the intended way either. Equality rows are a large share of the
  population (on `square47_0_100`, almost all of it).
- **The row stays enforced.** It constrains `x`, and under the optimistic
  convention `x` must keep the follower feasible. Deleting it changes the
  feasible set; re-tagging it as a leader row would shift
  `ul_num_primal_constraints` and with it every index keyed off the UL/LL
  split (`C_rows_for_primal_var_idxs_`, `build_d_rows`, the dual column
  layout, the SD template). Pinning the dual buys the same reduction with
  none of that blast radius.

Ordering: the commit rides inside `apply_dual_side`, hence **before** C1.d's
`apply_dominated`. Both run in `KktReformulation::derive_dual_facts()`, which
writes them onto the dual-column facts table (`data/dual_column_facts.hpp`)
before the dual block exists and owns this ordering (and the rule that every
fact precedes pair registration); the closed form is the step between them.
That is required — C1.e is a λ-pin SOURCE, and C1.d is
deliberately last among those because a witness λ pinned to 0 can absorb no μ.
It could not collide with a C1.d witness in any case: a witness row is a
SINGLETON in the follower columns, which an empty-D row is not
(`dominated_bounds` bails on `j < 0`).

An empty-D row contributes nothing to `dcol_idx_`, so its λ column appears in
no stationarity row and no stationarity FBBT reads its interval.

Side effect on the SD template: the λ box is the single point `[0, 0]`, so
the link is folded away (a zero term) at template install and again at the
root (the constant-factor fold) rather than estimated -- it can no longer
veto coverage.  (This replaced the C1.e-only skip, `sd_row_contributes_nothing`,
and the build-time gate it fed; both are deleted.)

### C1.d Records & stats

Wire the old branch's `LL_Reduction` POD design properly this time:
`{kind, var_or_row_idx, value}` per reduction, aggregated into
`LL_Presolve_Stats { duality_fix_lb/ub, dead_rows, forced_rows,
bound_releases, lambda_pinned, pairs_removed, fbbt_rounds, secs }`.
`pairs_removed` (Δk) is the headline number.

## 3. Component C2 — scratch FBBT in `complementarityBoundTighten`

`HPresolve.cpp`: upgrade `freshImpliedBounds` from one-level residuals over
committed hard bounds to a bounded **scratch fixpoint FBBT** (local lb/ub
arrays over all columns, members included, seeded from hard bounds; K
rounds, default 2, env `BEERS_COMPL_FBBT_ROUNDS`, 0 = old behaviour).
Nothing is committed to the model except what the *existing* pair rules
already commit (λ fixings, side fixings, row pinning) — those rules simply
read stronger certificates. This gives the in-solver presolve the
`general*`-class deductions at root and after restarts even when C1 is off
(and catches anything C1's data-level pass can only see post-reformulation).

Guard: the scratch arrays must never leak into `implColLower/Upper` or any
recorded implied bound (the member guard at `changeImplCol*` stays intact).

## 4. Component C3 — λ-ub FBBT (now in HPresolve)

C3 used to run in the front end: the stationarity interval FBBT over the
dual columns, committing every finite λ/μ upper bound onto the KKT model
(`LLPresolve::lambda_fbbt_commit`, behind its own environment switch).  It is a
presolve of the REFORMULATED model, so it moved:
`HPresolve::complementarityBoundTighten` commits the finite upper bounds its
scratch FBBT pass (all rows, members included) derives on the pairs' DUAL
members as hard bounds, with C3's cap (1e14) and no margin,
tighten-only, leaving the <= eps band to the existing λ := 0 rule.  The
front-end function and its env gate are deleted.

Scope: the old C3 bounded every dual column; HPresolve covers the same
ground in two places.  The pairs' dual members get their ubs from the
tighten call as above.  The FREE duals of '=' rows -- no pair, so no member
commit -- get theirs from `HPresolve::complFreeDualUbPass`, which runs
before `initialRowAndColPresolve`, next to the infeasibility prescan: the
front end publishes them (`bilevel_.follower_free_duals`, original indices,
row duals only), and the pass runs the scratch rounds over the rows they
appear in and commits the finite ubs with the same cap, WITHOUT
the <= eps skip (no pair, so no λ := 0 rule owns that band; on the square
instances every such ub is exactly 0).  The early placement is what lets the
prescan prove a stationarity-infeasible follower Infeasible before the
initial sweep (square47_50_50 25.0 -> 16.0 s, square41_50_50 11.5 -> 7.8 s;
SD root finite λ corners 20 -> 43 / 17 -> 37 on the _0_100 variants).  The
fixed-side μ stays unbounded by construction: it is a bound dual, never
listed.  Espresso: identical status, objective and nodes on 155/155; the
pass fires on 8 instances (159 bounds).  (internal/presolve_ownership_brief.md)


### Committed dual bounds carry no margin

Both commit sites (`complFreeDualUbPass` and the member commit in
`complementarityBoundTighten`) commit the scratch bound `s` as computed,
clamped to the column's lower bound, as presolve and domain propagation
commit their implied bounds.

An outward margin (`s + 1e-9 (1 + |s|)`) would be a bound but not a value for
the multiplier.  Presolve fixes a dual at its upper bound (a forcing
stationarity row, a singleton row whose implied lower bound meets it, equal
bounds, dual fixing), substitutes it through a doubleton equation that hands
the bound to another column, or derives further bounds from it.  The
strong-duality template remap folds a removed multiplier with the value
presolve fixed it at, so a margined value misses the exact multiplier by the
margin, the exact identity cancels around it, and the folded strong-duality
row is left with coefficients and a side of size `1e-9`.  Domain propagation
divides by them, and a scaling LP solver scales the row to order one; either
turns a `1e-8` violation into a wrong `Optimal` or a wrong `Infeasible`.

An interval bound carries only the rounding error of its row sums: for a row
`sum_j a_j x_j <= b` the bound on `x_k` is `(b - sum_{j != k} a_j l_j) / a_k`,
with an absolute error below `(n + 2) u (|b| + sum_j |a_j| max(|l_j|, |u_j|))
/ |a_k|` per round (`u` the unit roundoff, `n` the row length), and the
scratch pass runs two rounds.  A committed bound therefore excludes at most
points that violate it by that amount.  Measured as the change of each
committed bound when the scratch rounds run with upward and with downward
rounding: over the 434 curated instances under `lp-lp` and `mip-lp`
(164940 commits on 182 runs) at most `2.1e-13` absolute and `2.3e-14`
relative, against a feasibility tolerance of `1e-6`.  A margin of
`1e-9 (1 + |s|)` would not cover the case where the error is large either
(cancellation in a row with large terms and a small `s`): it scales with
`s`, not with the terms.

The margin came from the front end's bound commit, which copied it from the
bound-LP refinement of the strong-duality cuts.  There it guarded bounds read
off an LP optimum, which carry the LP's tolerance, and a McCormick facet
exactly tight at the optimum (`miblp_20_20_50_0110_15_5`).  That refinement
is deleted; interval bounds have no LP error to cover, and the instance
solves to `-285.819983` with the bounds committed exactly.

Regression: the `beers_synth_sd_fold_tolerance_*`,
`beers_synth_sd_margin_singleton_*` and `beers_synth_sd_margin_doubleton_*`
ctest cases.

## 5. Component C4 — reporting & docs

- `solver.h`: add a doc section ("Lower-level presolve") to the class
  header comment describing C1–C3, the regime rule, and the env gates.
- Runtime report: a stats block printed after `build_model()`, next to the
  existing "Bilevel structure" output (`solver.h:102` area): fixings,
  dead/forced rows, releases, λ pins, Δk pairs removed, λ ubs committed,
  FBBT rounds, wall time. Print nothing when every count is zero and the
  gate is on (one quiet line), full block when something fired.

## 6. Tests (acceptance)

1. Unit: duality-fixing sign convention (both senses, both bound sides,
   `d_j = 0` must NOT fix — the optimism catch).
2. Synthetic ctests (port the old branch's pattern: tiny instance + strict
   known optimum, now in `beers/check/reference_optima.txt`): `synth_dualfix`,
   `synth_deadrow`, new `synth_elastic`
   (elastic row whose λ pins positive → row must flip to equality and the
   optimum must be preserved).
3. Full existing `beers_` ctest suite green, gates on AND off.
4. Trigger checks (vendored instances): `general20-*` must report dead rows
   / releases / λ pins consistent with the sweep CSV; optimum identical to
   gate-off run on every vendored instance.
5. External xu check (manual, instances in
   `bilevel-solvers/instances/benchmark-sets/benchmark-mixed-integer/`):
   duality fixings ≈ sweep counts (~477 on xuLarge1000-2), optimum matches
   gate-off baseline.

## 7. Non-goals (documented decisions)

- Parallel row/col crush: measured ≈0 relevance on our families (old branch:
  ~8% of instances, 0 on mixed-integer); revisit only with new instance sets.
- Regime-2 certificates and the two-tier follower-data guard: sweep measured
  zero incremental coverage; do not build until an instance family demands it.
- Structural `InstanceData` shrinking + bilevel postsolve: only worth it if
  bound-pinning is ever shown to leave measurable performance on the table.

## 8. Backlog

Carried over from the extension list of the former `architecture_flow.html`
(issue #106); not built or measured.

- **Outer presolve loop.** Re-run duality fixing (C1.a) after the FBBT's
  dead rows (C1.b) unblock columns. It needs the equality guard (C1.a skips
  a `y_j` that touches an LL equality row) to exempt the rows presolve itself
  flipped to equality. Today each rule runs once, in the order C1.a, C1.b,
  C1.c, C1.d (`LLPresolve::run`).

---

# Migrated from source comments (2026-08-14)

# Staged: lower-level presolve (from source comments)

## Component overview as run by the solver (from solver.h, class header)

Before the KKT reformulation is built, a follower-only presolve (LLPresolve,
beers/core/ll_presolve.h) reduces the bilevel instance:

- C1.a duality fixing: a follower variable whose (maximize-convention)
  objective coefficient strictly prefers one bound while all of its '<='-form
  LL row coefficients make that move feasibility-safe sits at that bound at
  EVERY follower optimum, for every leader decision -- its bounds are pinned
  (lb = ub) and both of its bound pairs are skipped. Zero-coefficient
  variables are never fixed (optimistic tie: the leader may prefer a
  non-bound optimum).
- C1.b fixpoint interval FBBT over the LL rows (scratch boxes only): dead
  rows (never binding -> lambda := 0, row pair skipped), forced rows (always
  binding -> sense flipped to '=', free dual, no pair), and bound releases (a
  follower bound that can never be active -> its mu := 0, bound pair skipped;
  the bound itself is NOT moved).
- C1.c elastic chain: interval FBBT on the KKT stationarity system with the
  C1.b releases applied; a lambda pinned to a positive value means its row
  binds at every KKT point (sense flipped to '='), a lambda pinned at 0 is
  treated like a dead row.
- C3 lambda-ub FBBT: moved into HPresolve (section 4).

Env gates: bilevel_presolve_lower_level (master, default on; "off"/"0" disables),
sub-gates bilevel_ll_duality_fixing / bilevel_ll_dead_rows / bilevel_ll_elastic_chain. A stats
block ("Lower-level presolve") is printed next to the "Bilevel structure"
report after build_model().

## MAX-convention code witnesses (from ll_presolve.h, file header)

The follower objective `data.dl` is stored in MAXIMIZE convention. Two
independent witnesses in the code base:

- InstanceLoader::cl_dl() stores dl = -1 * ll_obj_sense * coeff with
  ll_obj_sense == 1 meaning the aux file MINIMIZES -- i.e. an aux-min
  objective arrives NEGATED; and
- ModelBuilder::lower_level() sets the LL model to hgs_maximize().

## C3 rationale (historical: the front-end lambda_fbbt_commit, now deleted)

The C3 FBBT was seeded from the KKT model's CURRENT dual column bounds (so it
sees the C1 zeroings and the equality rows' free lambdas). The derived
bounds are master-valid facts: any KKT point's dual block satisfies
stationarity + the dual sign constraints, and the derived bounds are interval
consequences of exactly those -- committing an implied bound never changes
the feasible set, but it feeds the McCormick / OBBT / SD / Balas machinery.

## Fixed-side mu clamp bug (fast0507/vpphard) (history; front-end lambda_fbbt_commit)

Now moot by construction: the fixed-side mu's pair is never registered, so
it is not a complementarity member, and HPresolve's member-ub commit (C3's
home now) never touches it; nor does the free-dual pass, whose list holds
row duals only (that mu is a bound dual with lb = 0).  The history below is kept because the
invariant -- that mu must stay free-ranged -- still holds.

Do NOT clamp the FIXED-side bound dual of a duality-fixed variable. C1.a
pins y_j at one bound and apply_dual_side deliberately leaves that side's mu
free-ranged [0, inf): stationarity row (*) becomes
mu_fixed = d_j - sum_i D_ij lambda_i, and that mu is the ONLY term left to
absorb the follower reduced cost (the opposite-side mu is zeroed). When
every LL row incident to y_j is dead (lambda_i := 0) the stationarity FBBT
pins mu_fixed to exactly d_j and C3 would commit mu_fixed <= d_j. The commit
is *redundant* (stationarity + the committed lambda := 0 already force
mu_fixed = d_j, so no branching lever is lost by skipping it), but NOT
inert: turning that free dual into a finite-ub column flips it from "kept
free" to "clamped" in the downstream complementarity presolve / node
strong-duality handling, which then reports feasible nodes as Infeasible
(the fast0507_0_100 / vpphard_50_50 bug -- the interaction of C1.a duality
fixing and C1.b dead rows, surfaced through C3). Skipping the fixed side
keeps every sound reduction (dead-row lambda := 0, opposite-side mu := 0,
and all non-fixed-side C3 bounds still commit) while honoring
apply_dual_side's free-mu invariant.

## Tolerance provenance (from ll_presolve.h, constants)

- kObjEps kept at 1e-7 (not 1e-9) so a file-level rounding artifact of an
  intended zero cannot silently violate the optimism catch (review finding 4).
- kCertEps = 1e-6 also matches the certificate-ceiling prototype
  (scripts/ll_presolve_sweep_prototype.py, EPS = 1e-6); kImprEps is
  prototype parity.
- The kDivEps division guard was review finding 3.

## C1.b fixpoint necessity + regime-1 proof (from ll_presolve.h, fbbt_rows_and_bounds())

The model's follower bounds are never tightened because a derived y-bound
would change follower data consumed by greedy / fathoming / PADM -- the
scratch bounds serve purely as certificates.

The fixpoint is essential: single-round interval arithmetic provably misses
the general* reductions (dense-row activities become finite only after y-ubs
propagate in).

Regime-1 soundness of using OTHER LL rows in a certificate: a dead/forced/
release fact must hold at every FOLLOWER-FEASIBLE point, and
follower-feasible points satisfy all LL rows simultaneously. Using
C1.a-pinned boxes is sound compositionally: the deductions then hold on the
pinned model, which is the model actually solved (and the pinning itself
preserved the follower optimal set).

## C1.c flip-verification argument (from ll_presolve.h, elastic_chain())

The C1.b results (released mu := 0, dead lambda := 0, fixed vars'
opposite-side mu := 0) all become COMMITTED model facts in apply_dual_side,
so they are valid FBBT inputs regardless of what else changes. A positive
pin flips the row to '=': the flipped model's feasible set only keeps points
every KKT point satisfies anyway.

FLIP VERIFICATION (soundness subtlety beyond the spec's letter): a pin
derived WITH lambda_r's own sign constraint might not survive the flip,
because the flipped model's lambda_r is FREE -- a "flipped-KKT" point could
then carry lambda_r < 0, which does NOT certify follower optimality over the
ORIGINAL (larger) '<=' feasible set. So flip candidates are re-verified with
ALL candidates' lambdas relaxed to free; candidates whose pin does not
survive are dropped (monotone shrink, terminates). The 0-pins and any pin
VALUES reported are taken from the FINAL verification run for the same
reason. (Forced rows from C1.b need no such check: there the '<=' and '='
feasible sets coincide, so any dual sign is certified.)
# ll_presolve_spec narrative moved from core presolve source comments

## Complementarity bound tightening: history and motivating instances (from beers/forked/presolve/HPresolve.cpp, complementarityBoundTighten)

Certificate freshness history: the original soft-bound Phase 2 fixed the
complementary side from implColLower and measurably produced spurious
infeasibility; the freshly computed hard-bound certificate is its sound
replacement.

The chained fixpoint propagation (every fixing shrinks a hard bound, which
strengthens the residual bounds of the remaining pairs) is what an SOS-aware
presolve does when it "eliminates redundant SOS constraints" wholesale, and
releasing a resolved pair is the complementarity analogue of eliminating a
redundant SOS1 constraint.

Scratch-fixpoint upgrade (spec component C2), motivation: one-level residuals
over hard bounds miss every fact that needs two hops of propagation through a
*member* column, because member implied bounds are never recorded (the guard
in changeImplColLower/Upper) and member hard bounds only move when a pair rule
commits.  The general* KKT models are the motivating class: the 'inter' rows
imply finite y-upper bounds, and only with those do the dense follower rows
become provably non-binding / the y-lower bounds provably positive.
Soundness argument: scratch bounds are derived from the row system + hard
bounds by interval arithmetic only, hence valid inequalities for every
feasible point of the relaxation (a fortiori of the complementarity problem);
the deductions COMMITTED are exactly the pre-existing ones.

---

# Component C5 — vacuous-dual redundancy release (bilevel_presolve_compl_redundancy)

Env gate `bilevel_presolve_compl_redundancy` (default **ON** -- `beers_env_on(..., true)`
at `HPresolve.cpp`; set `0`/`off` to disable).  This was documented as an
off-by-default experiment arm until 2026-09, which understated the risk
surface of a soundness-critical release rule.  Implemented in
`HPresolve::complRedundancyRelease`, called at the end of every
`complementarityBoundTighten` fixpoint, before the release sweep; every fix
is committed via `changeColUpper(lambda, 0)` so
`releaseResolvedComplementarityPairs` drops the pair through the standard
path.

## Motivation (measured)

On `sorrell3_0_100` CPLEX's presolve removes ALL 170,186 complementarity
conditions; waves 1+2 (512 duality fixings + 42,990 dead rows) match our C1,
but the remaining 126,684 SOS fall to an aggregator cascade (209,732
substitutions through the stationarity equalities) that we had no analogue
of: our root LP then grinds 66k simplex iterations (54.6s).  Structural
cause, verified on the model dump: C1.a fixes ALL follower variables, so
every surviving lambda is a zero-cost column whose entries sit only in (i)
stationarity rows of FIXED variables, each carrying a free-ub cost-0
column-singleton mu that absorbs any lambda value, and (ii) the -R block
(lin_sd + OE rows), where the move lambda -> 0, z -> z - t*lambda is
feasibility-preserving.  The complementarity conditions constrain nothing;
only member protection keeps the dual block alive.

## The rule

Release pair (s, lambda) — column- or row-based — by fixing lambda := 0 when
lambda is continuous, cost-0, lb in [-eps, 0], the dual (`second`) side of
EXACTLY one pair and no pair's primal side, and a per-row certificate shows
the map

    lambda -> 0,   z -> z - t*lambda   (one optional helper column z),
    w -> (rhs - rest)/a_w              (one absorber per equality row)

turns EVERY feasible point of the current pair-constrained model into a
feasible point with identical values elsewhere.  Row classes over the union
of lambda's and z's rows:

1. **Absorbed equality row**: contains a cost-0 continuous non-member column
   singleton w whose forced value `(rhs - rest)/a_w` is interval-contained
   in w's bounds over the hard boxes of all other columns, with the standard
   scale-aware margin (`complCertMargin/|a_w|`).  Activity is invariant, so
   the row is member-safe.  Rows containing any free column other than w
   fail automatically (infinite residual).
2. **Twin-exempt inequality**: another one-sided row K of lambda's column
   has, in <=-normalized form, exactly identical coefficients everywhere
   except lambda and `rhs_K <= rhs_E`.  At the mapped point lambda = 0, so
   act(E) = act(K) <= rhs_K <= rhs_E.  K stays enforced in class 3
   (exemption cannot chain through an unenforced row); coefficient equality
   is exact fp equality (the rows come from the same generator), no
   tolerance.
3. **Direction inequality** (<=-normalized, coefficients a'_lam, a'_z): the
   per-unit activity change -a'_lam - t*a'_z must be <= 0; all such
   conditions are one-sided linear constraints on t and the release fires
   iff their intersection with t >= 0 is nonempty.  Rows whose activity
   changes must not be complementarity member rows (their residual feeds
   another pair).

## Soundness argument

The mapped point P' preserves the objective (all moved columns are cost-0),
satisfies every remaining pair (no other pair's member moves) and pair p
itself (lambda = 0 zeroes the product).  Because P' is primal feasible, dual
feasible (stationarity rows are absorbed exactly) and fully complementary,
it is a genuine KKT point: strong duality holds at P', so every SD-derived
downstream certificate (lin_sd row, OE rows, z-free sd-template cuts,
compl-probe deductions) remains valid at P'.  Hence fixing lambda's ub to 0
preserves the optimal value and at least one optimal solution, and no
downstream all-KKT-point certificate is endangered.

Why the blanket dual-reduction ban (`hasComplementarity()`) does not apply:
the generic dominated-column rule is blind to the pairs; this rule demands
lambda be the dual side of exactly one pair, moves only non-member columns,
and its mapped point satisfies every pair by construction.

Numerics: interval claims (absorbers) carry the standard scale-aware margin.
The t-direction conditions are exact coefficient arithmetic evaluated in
plain floating point; a binding condition can be off by sub-ulp rounding —
orders of magnitude below primal_feastol — the same class of honest,
documented gap as the C2 scratch floor (docs/propagation_hardening.md).

Work caps: lambda/helper column length <= 32 nonzeros, absorbed/twin/scanned
row length <= 64, <= 4 helper candidates per lambda.  Anything larger is
skipped, never half-checked.

## Rules considered and rejected

- **Always-binding release (candidate a)**: `row provably binding at every
  feasible point => pin row active` already exists (`row-pin-active` in the
  tighten fixpoint); no stronger sound version was found — an implied-bounds
  variant is a near-equality claim against the row's own limit, exactly the
  case propagation_hardening.md documents as unhardenable.
- **Stronger never-binding via multi-round scratch bounds without margin**:
  rejected; multi-row chained interval error has no defensible per-round
  bound (same reason the C2 scratch floor is unmargined and confined).
- **Naive singleton-lambda (candidate c, literal)**: "lambda appears only in
  its own stationarity column" is NOT sufficient on its own — the
  stationarity row is an equality and fixing lambda := 0 shifts it onto the
  other duals; sound only when the row can provably absorb the shift, which
  is exactly the absorber certificate above (class 1).
- **Linear-direction-only rule (no twin exemption)**: fails on rows kept
  redundant by a tighter sibling (sorrell3's UL-UL OE1 vs compl-OE facets);
  the twin rule captures those without any interval arithmetic.
- **Wrapper-level "all follower vars fixed => skip all pair registration"**:
  strictly weaker (fires only in the all-fixed case), bypasses the
  in-presolve release path the task requires, and the HPresolve rule
  subsumes it; not built.

## Measured results (2026-08-16, scratch build of bilevel tip)

- `sorrell3_0_100`: gate OFF 56.9s (root LP ~54s, 66k iters); gate ON all
  126,684 row pairs released in presolve, presolved MIP 43,636 rows x 512
  cols (exactly CPLEX's reduced model), root LP 0.09s, total 2.17s,
  objective -256 (matches).  CPLEX (sos1_kkt): 9.4s.
- `neos-873061_50_50`: all 46,568 row pairs released (its LL presolve also
  fixes all follower vars), objective 258644.419889 (matches), 21.97s vs
  23.93s baseline, root LP 21.2s -> 19.5s — the residual cost is the
  base-LP engine gap, not the pairs.
- 12-instance sweep (2AP05-1, weish10.dat-100, rndgraph-80_3-3-3_002,
  interdiction35-6, K5030W09.KNP, fast0507_0_100, vpphard_50_50,
  bmilplib_310_10, general20-20-20-20-20-10, xuLarge500-1,
  OR10x250-0.75_4.dat-100, tree-80_2-2-2_002): all statuses/objectives match
  the sweep2-defaults-300 baselines (see session report for the table).
  Where duals are genuinely needed the rule stays quiet: bound-dual pairs
  make the stationarity mus members, so no absorber exists and no release
  fires.

### C5 validation-coverage note (2026-08-16 review)

The 12-instance cross-family sweep exercises mostly the DECLINE path (the
rule fires 0 times on 10 of 12).  The firing-path evidence, all
objective-exact vs sweep2-defaults-300: sorrell3_0_100 (126,684 releases),
sorrell3_50_50 (63,265), neos-873061_0_100 (87,420), neos-873061_50_50
(46,568), neos8_50_50 (10,342), neos-933966_50_50 (3,059; TL with identical
incumbent 12320).

---

# Component C6 — up-front complementarity infeasibility prescan (bilevel_presolve_compl_prescan)

Default **ON**; `bilevel_presolve_compl_prescan=off` restores the pre-C6 behaviour exactly.
Implemented in `HPresolve::complInfeasiblePrescan`, called from
`HPresolve::presolve` immediately **before** `initialRowAndColPresolve`.

## Motivation (measured 2026-09-10)

Four curated instances are lost to CPLEX without ever entering the search
tree (`Nodes 0`): the verdict is `Infeasible` and it is decided in presolve.
On `square47_50_50` CPLEX spends 0.77s and reports *"Inconsistency between
regular and SOS constraints"* — a fast **abort**, not a fast presolve.  We
reach the *same* verdict, but only after the full scan (21.3s presolve in
`rootdefault-300`).

The reason is placement, not capability.  Our verdict comes from
`checkRowInfeasible` inside `rowPresolve` (`HPresolve.cpp`), reached only
after `complementarityBoundTighten` has committed `lambda := 0` on a pair
whose primal residual is provably positive, and after that commit has
propagated into some row's activity bounds.  `complementarityBoundTighten`
runs inside `fastPresolveLoop`, i.e. **after** `initialRowAndColPresolve` —
the single most expensive pass on a dense KKT model (measured: 10.95s of
square47's 18.73s).  On `square41_50_50` the verdict lands after 58,430 row
and 104,573 column deletions.

## The rule

For every column pair `(s, lambda)` with reference bound `bv` and side
`at_upper`, compute one-hop fresh implied bounds (`complFreshImpliedBounds`
with an INVALID scratch, i.e. the pre-C2, scale-margined, one-hop
certificate only) and test the **conjunction**

    residual(s) >= r_lb > eps    AND    lambda >= lb_l > eps

where `residual(s) = at_upper ? bv - value(s) : value(s) - bv`.  Row pairs
use the row's tracked activity bounds (`getSumUpper`/`getSumLower` with
`complCertMargin`) as the residual certificate — the same `nonbinding`
certificate the tighten fixpoint uses.  Either conjunction firing returns
`Result::kPrimalInfeasible`.

Cheap side first: `lambda`'s implied lower bound is scanned before the
primal side, so the (much more common) pairs with a vacuous dual bound cost
one column scan instead of two.

## Soundness

1. `complFreshImpliedBounds` derives its bounds from the current hard column
   boxes by one-hop row residual arithmetic carrying the standard
   scale-aware outward margin (`complCertMargin`).  They are therefore valid
   at every feasible point of the linear relaxation, a fortiori at every
   feasible point of the complementarity problem.
2. Complementarity states `residual(s) * lambda == 0` with both factors
   `>= 0`.  If both are provably `> eps` at every feasible point, the
   product is `> 0` there, so no feasible point exists.
3. **Both halves are already-trusted certificates.**  `r_lb > eps` is
   exactly the `col-slack-pos` rule's certificate (which *commits*
   `ub(lambda) := 0` on it) and `lb_l > eps` is exactly the `col-dual-pos`
   rule's (which *commits* a pin of `s` at `bv`).  The prescan only tests
   their conjunction — a strictly weaker action than either commit.  The
   same conjunction is already an in-tree infeasibility proof at
   `releaseResolvedComplementarityPairs` (`if (sPos && lamPos) return
   Result::kPrimalInfeasible;`), there read off committed hard bounds; the
   prescan reads valid implied bounds instead, which is equally sound.
4. The multi-round chained C2 scratch bounds — whose unmargined floor is a
   documented open gap — are **deliberately excluded**: the prescan passes
   an invalid `ComplScratchBounds`.
5. **Read-only by construction.**  No `changeCol*`, no `changeRow*`, no
   postsolve record, no deletion; the only mutable state it touches is a
   function-local `rowScaleCache`.  A run in which the prescan does not fire
   is therefore bit-identical to a run without it, which is what makes
   `bilevel_presolve_compl_prescan=off` an exact A/B and confines the entire risk surface
   to the instances on which it fires.

## Placement note (why not earlier still)

The prescan needs `impliedRowBounds`, which `okSetInput` builds; it cannot
move ahead of `setInput` without re-implementing the residual bookkeeping
and the margin outside `HPresolve`.  On square47 `setInput` is ~2.7s of the
remaining presolve time — a further, separate opportunity, deliberately not
taken here because it would duplicate the certificate machinery.
