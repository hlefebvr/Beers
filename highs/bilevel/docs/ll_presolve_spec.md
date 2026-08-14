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
  (the existing `ub <= 1e-8` guard in `add_complementarity_slacks`
  then skips registration).
- Dead LL row (never binding) — fix its λ column ub to 0 after
  `dual_lower_level`; the row pair is skipped by the same guard. The primal
  row remains in the LP (harmless; internal presolve may drop it as
  redundant on its own).
- Pinned-active LL row (elastic chain) — flip the row's sense to equality in
  `data_.constraint_sense` before `hpr`; equality LL rows get free duals and
  no row pair (existing behaviour in `add_complementarity_slacks`).

Rationale: the recon showed every downstream consumer (solution handler,
checker, pair indexing) derives offsets from `data_` sizes and the
`ll_var_with_lb/ub_idxs` lists; structural shrinking would require touching
all of them plus a re-expansion pass. Bound pinning delivers the same Δk
(pairs not registered = branching dimensions removed) at ~zero risk.

## 2. Component C1 — `LLPresolve` (new: `highs/bilevel/core/ll_presolve.hpp`)

Runs at the top of `KktReformulation::build_model()` on `data_` +
`primal_vars`, before `hpr`. Env gate `HBS_LL_PRESOLVE` (default **on**;
`HBS_LL_PRESOLVE=off` disables; sub-gates `HBS_LL_DUALITY_FIX`,
`HBS_LL_DEADROWS`, `HBS_LL_ELASTIC` for A/B).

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
rounds, default 2, env `HIGHS_COMPL_FBBT_ROUNDS`, 0 = old behaviour).
Nothing is committed to the model except what the *existing* pair rules
already commit (λ fixings, side fixings, row pinning) — those rules simply
read stronger certificates. This gives the in-solver presolve the
`general*`-class deductions at root and after restarts even when C1 is off
(and catches anything C1's data-level pass can only see post-reformulation).

Guard: the scratch arrays must never leak into `implColLower/Upper` or any
recorded implied bound (the member guard at `changeImplCol*` stays intact).

## 4. Component C3 — λ-ub FBBT at model build

After `ModelBuilder::dual_lower_level` appends dual columns with `[0, inf)`
bounds: run the same stationarity interval FBBT as C1.c (no releases needed
— it already yields e.g. `λ ≤ d_pen` from elastic doubletons, 20 finite ubs
per `general*` instance in the sweep) and **commit finite λ/μ upper bounds
as column bounds** on the KKT model. These are master-valid facts derived
from stationarity + dual sign only; they feed McCormick/OBBT/SD/Balas
machinery ("the interdiction lever is finite λ bounds"). Env gate
`HBS_LAMBDA_FBBT` (default on). No follower-primal data is touched, so no
component-guard concern arises.

## 5. Component C4 — reporting & docs

- `solver.hpp`: add a doc section ("Lower-level presolve") to the class
  header comment describing C1–C3, the regime rule, and the env gates.
- Runtime report: a stats block printed after `build_model()`, next to the
  existing "Bilevel structure" output (`solver.hpp:102` area): fixings,
  dead/forced rows, releases, λ pins, Δk pairs removed, λ ubs committed,
  FBBT rounds, wall time. Print nothing when every count is zero and the
  gate is on (one quiet line), full block when something fired.

## 6. Tests (acceptance)

1. Unit: duality-fixing sign convention (both senses, both bound sides,
   `d_j = 0` must NOT fix — the optimism catch).
2. Synthetic ctests (port the old branch's pattern: tiny instance + strict
   `--expect-obj`): `synth_dualfix`, `synth_deadrow`, new `synth_elastic`
   (elastic row whose λ pins positive → row must flip to equality and the
   optimum must be preserved).
3. Full existing `hbs_` ctest suite green, gates on AND off.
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

---

# Migrated from source comments (2026-08-14)

# Staged: lower-level presolve (from source comments)

## Component overview as run by the solver (from solver.hpp, class header)

Before the KKT reformulation is built, a follower-only presolve (LLPresolve,
highs/bilevel/core/ll_presolve.hpp) reduces the bilevel instance:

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
- C3 lambda-ub FBBT: after the dual columns exist, the same stationarity FBBT
  derives finite lambda/mu upper bounds that are committed onto the KKT model
  (master-valid implied bounds; they feed the McCormick/OBBT/SD/Balas
  machinery -- "the interdiction lever is finite lambda bounds").

Env gates: HBS_LL_PRESOLVE (master, default on; "off"/"0" disables),
sub-gates HBS_LL_DUALITY_FIX / HBS_LL_DEADROWS / HBS_LL_ELASTIC, and
HBS_LAMBDA_FBBT for C3 (independent of the master gate, default on). A stats
block ("Lower-level presolve") is printed next to the "Bilevel structure"
report after build_model().

## MAX-convention code witnesses (from ll_presolve.hpp, file header)

The follower objective `data.dl` is stored in MAXIMIZE convention. Two
independent witnesses in the code base:

- InstanceLoader::cl_dl() stores dl = -1 * ll_obj_sense * coeff with
  ll_obj_sense == 1 meaning the aux file MINIMIZES -- i.e. an aux-min
  objective arrives NEGATED; and
- ModelBuilder::lower_level() sets the LL model to hgs_maximize().

## C3 rationale (from ll_presolve.hpp, lambda_fbbt_commit())

The C3 FBBT is seeded from the KKT model's CURRENT dual column bounds (so it
sees the C1 zeroings and the equality rows' free lambdas). The derived
bounds are master-valid facts: any KKT point's dual block satisfies
stationarity + the dual sign constraints, and the derived bounds are interval
consequences of exactly those -- committing an implied bound never changes
the feasible set, but it feeds the McCormick / OBBT / SD / Balas machinery.

## Fixed-side mu clamp bug (fast0507/vpphard) (from ll_presolve.hpp, lambda_fbbt_commit())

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

## Tolerance provenance (from ll_presolve.hpp, constants)

- kObjEps kept at 1e-7 (not 1e-9) so a file-level rounding artifact of an
  intended zero cannot silently violate the optimism catch (review finding 4).
- kCertEps = 1e-6 also matches the certificate-ceiling prototype
  (scripts/ll_presolve_sweep_prototype.py, EPS = 1e-6); kImprEps is
  prototype parity.
- The kDivEps division guard was review finding 3.

## C1.b fixpoint necessity + regime-1 proof (from ll_presolve.hpp, fbbt_rows_and_bounds())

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

## C1.c flip-verification argument (from ll_presolve.hpp, elastic_chain())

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

## Complementarity bound tightening: history and motivating instances (from highs/presolve/HPresolve.cpp, complementarityBoundTighten)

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
