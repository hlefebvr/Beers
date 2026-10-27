# Primal slack-clause CGLP: native design pending additional-content review

Source-only native implementation prepared after this design; no LP calls or
builds were run while the current84-case timing study is active.
The ongoing uniform/SD/native resource-core timing remains isolated. This is
standard disjunctive separation of an independently certified improving-direction
clause, not a claim of a new intersection-cut or CGLP principle.

## Evidence and its exact limits

The six saved witness CGLPs all produce exactly replayed separating rows, each
different from a positive multiple of its selected slack box-sum row. Four
rank-face points have CGLP normalized violation .0317–.0440 while their selected
slack box rows are unviolated (normalized violation −.0264 to−.0400). The two
older slack controls improve from box violations .0501/.0740 to .1513/.1687.
These facts distinguish this resource-face disjunction from the already negative
unit-clause CGLP screen, where all ten repaired rows equaled the unit box row.

They do **not** yet prove extra content beyond every old family. The current
artifact marks `all_checked_old_rows_satisfied=false` for every witness: each
of the four rank-face points violates one saved unit-triangle row by .5; both
slack controls violate saved plain/floor-capped slack rows. The other agent is
reviewing replay and additional-content evidence. No native runtime decision
should be inferred from these six old points alone.

## Canonical source and proof domain

Use the raw pre-presolve packing detector, original item/gate order and a
verified unchanged original KKT binding. The shared internally detecting
`packing_price_mixing_cuts::bind_original_kkt` is a conservative first-version
binding contract even though the delivered rows use no dual columns. It rejects
stale reordered data, altered follower coefficients/objectives and unsupported
bound/gate layouts. It is stricter than mathematically necessary, which is fine
for a first valuable subset. Keep LP-LP only and the release automatic policy off.

Let z=(a,y), a_i=1−x_partner(i), with 0<=a,y<=1. The common polytope P uses
only genuine raw global constraints:

```
-W a <= d-W1,    F y <= b,    y-a <= 0,    0<=a,y<=1.
```

A slack direction receiver i, donors D, weights alpha, omitted resource s is
independently certified by `conic_exchange_cuts::certify_slack`:

```
p_i-p_D'alpha > 0,
F_ri-F_rD'alpha <= 0  for every r != s,
F_si-F_sD'alpha > 0.
```

Its global optimality clause is

```
a_i-y_i=0 OR some donor y_j=0 OR b_s-F_s y=0.
```

If every blocker is positive, a sufficiently small continuous improving step
is feasible, contradicting follower optimality. Strict objective improvement
preserves all optimistic follower alternatives. The direction proof borrows no
leader row. Genuine leader budgets enter only the common cut-validity domain P.
No incumbent U, scalar objective floor, price restriction or worker row is a
proof premise in this first version.

On P the zero-face terms are represented as one <= row each:

```
a_i-y_i<=0;    y_j<=0 for each j in D;    -F_s y<=-b_s.
```

Include **all** |D|+2 terms. Never omit a term because an LP status suggests
infeasibility. Normalize source rows by positive power-of-two scales, with
coefficients downward and RHS upward, as in `packing_maximality_cuts`. The
represented systems enlarge the genuine branch domains on nonnegative z;
certificates must use exactly those represented rows.

## Available native clauses versus saved fixtures

`conic_exchange_cuts::separate` already returns up to100 selector guidance
directions when its explicit `slack_assisted` setting is true. Those include
failed full-cone candidates; no conic row needs to be installed to obtain them.
`separate_slack_impl` already mines singleton, full-support and one-donor-deletion
bases, checks at most10000 algebraic candidates, and re-certifies each retained
slack direction without an additional selector LP.

However the PUBLIC `separate_slack` presently returns only up to10 violated
box-sum rows. That misses the four strongest prospective examples, whose source
box rows are unviolated. The private rank path already has `collect=true`,
retaining up to100 certified `candidate_clauses`, including nonviolated clauses.
The new `collect_slack_clauses` helper exposes that bounded collection
independent of rank activation or row reservation. Existing default paths remain
unchanged. Do not enable rank merely to
obtain guidance, and do not append its rows to the main model.

The four rank-face examples select receiver28, donors{2,26,35,56,59}, resource0
in saved native order. This is a one-donor deletion of a saved full selector
support{2,26,35,55,56,59}; hence the current native algebraic FAMILY can produce
it. That does not prove current native selectors will rediscover that full
support on the current first-root point, nor that a100-clause prefix contains
it. Actual native clause IDs, weights and raw resource maps must be logged and
replayed. The two controls use singleton donors and are also in the current
family. No saved witness direction or filename may be hardcoded as a native
source.

## Bounded CGLP and independent certificate

Reuse the concrete sparse CGLP construction in `packing_maximality_cuts.cpp`.
Its common primal rows and L1 normalization are suitable; replace only its
maximality terms with one independently certified slack clause. The older
radial-value builder supports multi-row terms but its U/L/policy machinery is
unnecessary here. Both builders are currently private implementation details;
a small new module can adapt the established implementation without changing
old negative-family behavior. Factoring a common concrete helper is optional,
not a reason to change validated old behavior in the first experiment.

For P={Gz<=h}, append branch row t_s z<=q_s. The CGLP chooses common gamma,
delta with per-term nonnegative multipliers, maximizing delta−gamma'zbar,
subject to gamma=−mu_s G_s, delta<=−mu_s h_s and ||gamma||_1<=1. It has
4n+1+(number_of_common_rows+1)*(|D|+2) columns.

The LP supplies **guidance only**. Clamp finite negative multiplier candidates
to zero. Two rigorous delivery constructions are available:

1. Match the Python replay: for each term, compute c_s=−mu_sG_s upward and
   d_s=−mu_sh_s downward; choose each common gamma_j=max_s c_sj and
   delta=min_s d_s. Since z>=0, every branch satisfies gamma'z>=delta.
   Each intermediate product/sum and final conversion needs directed bounds.
2. Reuse native maximality's finite-box repair: select represented common
   gamma, then certify each term by
   `delta_s=−mu_s h_s+sum_j min(0,gamma_j+(mu_sG_s)_j)` over z in[0,1].
   Set delta=min_s delta_s, with outward lower arithmetic throughout.

The first closely matches the new exact artifact and avoids trusting numerical
link-equation residuals; the second may retain a slightly stronger common gamma
when early stopping gives imperfect equations. Neither trusts status, objective,
reported dual feasibility or residual tolerances. A nonfinite or incomplete term
refuses the entire cut. Record certified_terms==expected_terms. The six retained
Python rows use the first construction. Do not describe floating directed bounds
as rational exact arithmetic; retain a separate rational test/replay instrument.

## Selection and budgets

Prepare a worker from the current target, capture its ordinary native first-root
point using the newly validated immediate stop hook, then call the pure selector
and clause collector on that point. No unit/slack/rank/radial worker row is needed.
Only newly certified CGLP rows leave the worker/preparation path. Thus an off arm
has no implicit base bundle; any private floor guidance requires a separate
explicit control later.

Eligible clauses require all cap/donor/resource blocker margins positive at the
source point. This filters impossible separation guidance, not proof terms.
Do **not** require positive box-sum violation. Deterministically rank up to100
clauses by normalized box-sum score (including negative scores), term count and
canonical IDs; try at most3 CGLPs. Re-certify each chosen source against canonical
raw data immediately before constructing its terms. Reuse a cached globally
valid source pool across bounded later probes, but append no old box rows.

A practical first envelope is10s total, at most3 root probes, at most100 selector
LPs/10000 algebraic candidates/100 retained clauses, donor count<=6, at most3
CGLPs/new rows. Give selection an explicit small allowance (e.g2s), each CGLP at
most2s and probes at most.5s; all setup, failed candidates, repair and delivery
are charged. Direct LPs share200000simplex iterations; native first-probe work
is recorded separately under its ordinary wall request. Keep a hard model-size
cap as well. At n100,k15,m15 and five donors the CGLP has4118columns,1400 link
rows plus term bounds/norm. At maximum n128,m64,k32 and six donors it has6409
columns and2048 link rows, with roughly115000nonzeros. No exponential subset or
branch enumeration is needed.

## Original-space delivery and validation

For a certified represented gamma'(a,y)>=delta publish

```
−gamma_a' x_partner + gamma_y' y >= delta−sum_i gamma_ai.
```

Use the SAME stored gamma_a in coefficients and constant; accumulate RHS
outward downward. Negation of represented coefficients is exact. Drop a positive
tiny LHS coefficient only with RHS compensation at its genuine unit maximum;
dropping a negative tiny term weakens because x,y>=0. Unit follower bounds are
proved by the original gates even if the unary target upper bound is infinite.
Alternatively inflate positive tiny LHS terms upward; document the actual choice.
Recompute violation after mapping and backend omission. Preserve every column,
original type and complementarity annotation; only eager primal >= rows are
published. A subsequent global-menu version would use its existing strict
original-column identity transfer, with no local node bounds in this proof.

Pure tests should cover strictness on a source with unviolated box row, all branch
counts, poisoned cached valid flags, raw/gate permutation, interrupted finite
multiplier guidance, nonfinite refusal, scaling/underflow and known true follower
optima. A live native producer test must publish at least one CGLP row without
publishing unit/slack/rank/RP rows. Exact saved replay must remain separate from
native wall/runtime claims.

Before any timing, require actual current-root mechanism checks on all seven
automatically detected cases, including source-pool identity, term coverage,
known KKT-point retention and main first-root/rootdone objective bounds. Compare
same-formulation before/after probes and keep zero gains. A full300s comparison
must count all preparation and preserve the complete cohort and controls. No
runtime improvement is established by the six saved witnesses or by this note.


## Prepared native source and review scope

The mathematical module is `slack_clause_cglp.{h,cpp}` with separate pure and
live CGLP tests. Its bounded certificate payload retains the represented proof
domain and multipliers for future independent rational export/replay; no debug
output option is introduced. The root owner is `slack_clause_root_cuts.{h,cpp}`.
`HBS_SLACK_CLAUSE_CGLP_CUTS=1` is an independent default-off parent;
`HBS_SLACK_CLAUSE_CGLP_MAXROWS=1/3` selects the proposed ablation. A zero row
allowance performs no probe/selector/CGLP. Existing conic/core/RP parents need
not be enabled. Source builds and actual cohort checks are pending.

The root owner has an explicit `add_clause_cut` helper for deterministic tests:
it internally canonical-binds the target and reruns source certification and
mathematical separation. Callers cannot inject a trusted valid row payload.
The analytic test uses reversed gate partners and the asymmetric raw leader
budget x0+2x1<=2; it verifies that canonical P instead uses2(1-a0)+(1-a1)<=2.
The actual published row is checked against a grid of analytical true follower
optima `y0=a0,y1=min(a1,1-a0/3)`. This avoids forcing the old witness into the
raw model with artificial follower bounds. The ordinary default-off entry has
its own zero-work test and raw/type/name/gate refusal controls.

`resource_core_price_floor::capture_native_first_lp` exports only the already
validated safe native stop path, without enabling its price-floor parent or
adding its rows. Its requested/charged native time, MIP iterations, status and
original point are returned separately. The conic collector likewise does not
enable a conic/rank parent, reserve slots or append base rows. Discovery uses
at most2s/100 selectors/10000 algebraic candidates/100 clauses across the root
owner, followed by at most3 one-second CGLPs. At most four native captures are
possible: the initial point and one after each successful row. All costs remain
inside the shared10s allowance; direct simplex work and native work are distinct.
`final_capture=1` means the latest published prefix was observed by a native
first-root capture, including an ordinary next-round capture before a no-source
exit. An unavailable final point cannot be interpreted as no bound improvement.


The root Stats retain at most3 actual published payloads: each full mathematical
CutResult (effective repaired source, normalized common/branch rows and final
nonnegative multipliers) plus the exact original-column coefficient/RHS payload
after mapping and tiny compensation. The optional TEST binary CLI
`hbs-test-slack-clause-root --export-proof FILE` exports one computed analytic
toy publisher payload as JSON binary64 hexadecimal strings. Its normal CTest
invocation is unchanged, and no production flag or dump path is added. Export
runs exactly the explicit one-clause CGLP after the collector/default-off checks,
then exits before native smoke tests. It must run only after current timing and
central validation; no export or LP was run during source preparation. An
independent rational replay should verify source improvement/retained rows,
raw-to-normalized domain enlargement, every Farkas term inequality, and the
final availability mapping/tiny compensation before native cohort timing.
