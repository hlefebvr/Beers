# Sd capacity bound

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged: SD capacity bound / gated-network structure (from source comments)

## Why the HPR bound is weak on gated networks + shield-point proof (from gated_network_structure.h, Consensus)

Why the HPR bound is weak here: all rows only UPPER-bound a, so the
relaxation plays an LL-suboptimal a (typically 0). Lower-level optimality
yields linear minorants of the follower value function: the follower can
always shield a region R whose entering edge rows are covered by gates (a
one-boundary-edge subtree costs one unit gate at the head of its entering
row; a whole component costs none), which keeps a_v >= 1 - y(R) on R
feasible. Hence for disjoint regions R_i with total gate cost <=
floor(LAM), at EVERY bilevel-feasible point

    sum_v w_v a_v  >=  sum_i W(R_i) (1 - sum_{v in R_i} y_{p(v)}),

W(R) = sum_{v in R} w_v. (Constructive feasibility of the shield point
a = 1 - y(R_i) on R_i, 0 elsewhere, x = gates; uses y_p <= 1. Idle
columns of the budget row are set to 0; every other LL column keeps its
actual value -- no matched row mixes it with a/gate columns.)

Idle columns of the budget row (issue #181). The detector accepts a
budget-row column that is neither a node nor a gate only if it is dominated
by 0: lower bound 0, LL weight <= 0 (MAX convention) and no LL row other
than the budget row. Then setting it to 0 keeps any follower point
feasible (lowering it only frees budget) and does not lower the follower
objective, so the shield point above, with every idle column at 0, is a
feasible follower point of value sum_i W(R_i) (1 - y(R_i)) and the minorant
holds at every follower optimum. UL rows containing an idle column do not
matter: the minorant uses only follower optimality, and every
bilevel-feasible point carries a follower-optimal response, so such a row
can only remove points. None of the three conditions can be dropped (the
rule is conservative, though: a column it refuses can still be harmless):
an idle column with lb > 0, with a positive weight or forced
up by a further LL row can take budget units away from the gates at a
follower optimum, and the cut then removes bilevel-feasible points. The
ctests `beers_synth_gatebud_attract`, `_forced` and `_lb` are one
counterexample each; before the fix the solver returned Optimal 1, 1 and 3
on them, against the true optima 0, 0 and 1. On the vendored instances
`tree-25_1-3-3_001` and `rndgraph-25_1-3-3_002` the budget row holds 3 and
6 idle columns, all of them dominated by 0.

## Reachability bound M_v = W(R(v)): domination proof (from gated_network_structure.h, reachability_bounds())

Weights, not a count: detect() accepts any dl[c] > eps as a node weight
(there is no w == 1 check). Every inter-fire instance shipped today has
w == 1, which is why a count happened to be correct; that is a property of
the current benchmark set, not of the derivation.

Validity: h_v <= M corresponds to a primal elastic s_v >= 0 on the relaxed
cap row a_v <= 1 - y_v + s_v with an M\*s_v penalty in a dualized objective.
Any solution with s_v > 0 is weakly dominated by setting s_v = 0 and
instead reducing every a_w with w in R(v) by min(a_w, s_v): each such w
only ever upper-bounds itself via edges whose tail is reachable from v
(that is what "reachable" means here), so shrinking a_v (and everything it
feeds forward into) by s_v never violates an edge row
a_w <= a_{tail(w)} + x_gate for tail(w) in R(v), and cap/budget rows only
upper-bound a_w, never require it to be large. The reduction touches
exactly R(v), so the penalty is dominated by M_v = W(R(v)) (worst case
every reachable node loses a full unit of its own weight) -- hence
M_v = W(R(v)) is a valid upper bound on h_v at SOME optimal dual solution,
for every y in the tree.

## Capacity bound: why it matters (vacuity measurement) (from dual_bound_provider.h, CapacityBoundProvider)

The SD block is neutralisable at the root exactly when the leader can buy
off every McCormick term inside its budget: concealing one unit of h_v
costs 1/M_v of leader budget, so the whole block is VACUOUS iff
sum_v 1/M_v <= Phi. With M_v = W(R(v)) -- which on these (symmetric) graphs
is the whole connected component -- that sum measures 2.000 against Phi = 3
on rndgraph-80_3-3-3_001: the McCormick block contributes literally
nothing, which is why the dual bound there does not move even at 16k nodes.
The capacity bound takes the same sum to 5.414 > 3, so the root row bites.

## Cyclic-component enumeration replacing the per-round MIP (from strategy_cuts.h, build_cyclic_candidates())

The enumerated closure replaces a per-round HiGHS MIP whose cost was fixed
per-run() overhead, not search; it is deterministic and dominates the MIP's
greedy bound (it also covers non-connected regions the MIP found but a
connected-only enumeration would miss). Only SMALL regions (|R| <= 3) or
NEAR-WHOLE regions (exclude <= 3) can have entering-cut <= budget
(measured: mid-size needs a large multi-edge cut).

## TestSdBruteForce scope discussion (from beers/check/TestSdBruteForce.cpp, file header)

SCOPE -- what this test does and does not prove. The synthetic instance is
trivially easy: baseline (all flags OFF) already solves it to the correct
optimum at 0 nodes, so every config reaches Status Optimal whether or not
bilevel_sd_exact_row does anything at all. The test is therefore a SOUNDNESS
regression guard, not a demonstration that the feature helps: it catches a
future change that makes the exact SD row cut off the true optimum (the
bounds would move off the brute-forced value), which is the failure mode
that would otherwise be silent. For evidence that the feature actually
improves the bound/node count, see the real 25-80 node inter-fire
instances (baseline does not finish within the time limit there); nothing
in that file measures that.

Config (b) also asserts the certificate FIRED on both the binary and the
continuous variant: the certificate gating bilevel_sd_exact_row is purely
structural -- declared types in data_ are meaningless under -r lp-lp,
which relaxes only model_ -- and the continuous twin guards against ever
reintroducing a declared-type check.

## TestSdCertRefusal variant details + review history (from beers/check/TestSdCertRefusal.cpp, file header)

- synth_sdcert_ulrow: a second UL row Y1+Y2+Y3 <= 0.5 beside LEADBUD <= 1
  -- a fractional touching row cuts the box+cardinality polytope; contrast
  synth_sdbrute_twobud, where a nested INTEGER second budget must keep the
  certificate firing. True optimum 2.5 at y = (0.5, 0, 0).
- synth_sdcert_fracphi: true optimum 2.5 at y = (0.5, 0, 0).
- synth_sdcert_lbbox: binarizing a [0.4, 1] var manufactures inconsistent
  bounds and a false "Infeasible" verdict.
- synth_sdcert_nonlam: the overlapping-interval structure happens to be TU,
  so the refusal is conservative -- the test pins the conservatism, and
  both arms agree on the optimum of 1.

Each of these fired the certificate and produced a wrong proven-"Optimal"
or a false "Infeasible" before the guards (adversarial review of the
structure-only certificate, 2026-08-04). Two of the variants have a
fractional-leader LP-LP optimum, so a wrongly-fired binarization visibly
moves the proven bounds.

## TestSdBound probe rationales (from beers/check/TestSdBound.cpp)

TIGHTNESS PROBE (BEERS_SDTEST_MCAP): the certified bound M_v = |R(v)| is only
known to be VALID; nobody has measured how loose it is. The LP floor of
the SD block behaves like n - Phi*M, so the gap between the true dual
requirement (smallest passing cap) and |R(v)| is exactly the headroom
available to the whole M avenue.

PAYOFF PROBE (BEERS_SDTEST_ZPAYOFF): printing sum_v 1/M_v for |R(v)| against
the capacity bound at incumbent Z is the whole case for switching bounds.

CAPACITY-BOUND PROBE (BEERS_SDTEST_CAPBOUND): |R(v)| is the connected-
component size, which on these (symmetric) graphs is the whole component --
large enough that the McCormick block is neutralisable at the root. The
per-sample flow-structure form h_v <= 1 + phi(y) * max(deg+(v)/Lambda, 1)
comes from: h_v <= 1 + out_v; each out-arc q_vw <= in_w <= p + t_w; and
Lambda*p + sum_j t_j <= phi(y) at optimality.

## SD-bound test vendoring history (from beers/check/CMakeLists.txt)

The two real gated-network instances used to be read from a sibling
BOBILib checkout named by a CMake/environment path, which meant that on any machine
without that checkout these tests silently vanished and the only remaining
bilevel_sd_exact_row coverage was beers_unit_sd_bruteforce -- an instance baseline
already solves at 0 nodes, i.e. no real coverage at all. Vendoring costs
~6 KB and makes the regression net unconditional.
# Staged from source comments: SD capacity-bound lazy tightening

## Why the static reachability bound is vacuous (from SdCapBoundCuts.h, file header)

The SD reformulation installs, per capped follower row, the static McCormick
row u_v - h_v + M_v * y_v >= 0 with M_v a valid upper bound on the dual
multiplier h_v.  The globally valid choice is the reachability bound
M_v = W(R(v)), which on these (symmetric) graphs is the whole connected
component -- large enough that the whole block is inert: concealing one unit
of h_v costs the leader only 1/M_v of budget, so the block is VACUOUS
whenever sum_v 1/M_v <= Phi.  That is measurably the case on the open
instances, which is why their dual bound does not move under the static
rows alone.

Derivation of the phi-aware replacement h_v <= 1 + phi(y) * max(outdeg(v) /
Lambda, 1): h_v <= 1 + out_v; each leaving arc dual q_vw <= in_w <= p + t_w;
and Lambda*p + sum_j t_j <= phi(y) at optimality.

## Silent column-space refusal cost debugging time (from SdCapBoundCuts.cpp, reportCapBoundRefusal)

A column-space refusal disables the separator for the WHOLE solve without
saying so; that silence is the exact failure mode the old
`model_ != orig_model_` guard produced, and it cost real debugging time
precisely because nothing announced it -- indistinguishable from "the
feature simply never helped".  Hence the once-per-process report under
BEERS_SD_CAPBOUND_DEBUG (the same pattern existed in the since-deleted
HighsProductMcCormickCuts).

## Cache keyed on mapping generation (from SdCapBoundCuts.cpp, separateLpSolution)

The emitted_M_ cache must be keyed on the mapping generation, not just the
link count: the presolve remap drops a VARIABLE subset each round, so after
a restart position i can denote a different node while the count
coincidentally matches, leaving the cache misaligned.  Bounded damage --
m_new is always recomputed from the current link, so no wrong row is emitted
-- but it silently suppresses useful emissions.
# Staged from kkt_reformulation.h -> sd_capacity_bound.md

## Why the sd-exact gates are what they are (from kkt_reformulation.h, enable_sd_exact_mode)

The exact rows have one builder (`KktReformulation::enable_sd_exact_mode`). It needs two facts and does not care where they come from: the linking leader columns are binary, and every follower row dual that multiplies one has a finite box.

Binarity is a per-column answer (`sd_exact::linking_binarity`), and the builder reads the answer, not its source.

- **Binarity, declared** (`-r mip-lp` only, since `-r lp-lp` relaxes the model): the linking column is an integer column with a box inside `[0, 1]`. No certificate is needed.
- **Binarity, implied** (both modes, for all linking columns or none): `leader_binarization_certified()`, the zero-sum certificate, and a network that is the whole lower level (`sd_exact::gated_network_covers_lower_level`). The structural fingerprint matched and the leader's own cardinality budget is `Phi <= n`, so the leader polytope projected to the linking columns is integral; the zero-sum certificate says the leader's objective is a positive multiple of the follower's value, which is concave in the leader (the follower value of an LP is concave in its right-hand side), so the leader minimizes a concave function over an integral polytope and a binary optimum exists, PROVIDED the follower is feasible at every point of that polytope: only then is the leader's feasible set on the linking columns the polytope itself. The certificate reads leader rows only, and the fingerprint accepts follower rows that touch no node or gate column; such a row with a leader entry makes follower feasibility depend on the leader point. Hence the third condition. Counterexample without it (`synth_sdcover_llrow`, found in the review of 2026-12-10): three capacity nodes with continuous `y_1, y_2, y_5`, leader row `sum y <= 2`, follower value `8 - 2 sum y`, and a follower row `sum y <= 1.5`; the optimum is 5 at `sum y = 1.5`, the best binary point gives 6. The builder then declares binary the linking columns that are not binary columns already. Declared types in `data_` are deliberately NOT consulted here: under `-r lp-lp` only `model_` is relaxed while `data_` keeps the source declarations, so they say nothing about the relaxation actually solved, and a genuinely continuous source instance can still be implied binary. The zero-sum certificate belongs to this source of binarity and to nothing else: the rows themselves are exact at every binary leader point whatever the leader's objective is ((C1) below).
- **Dual boxes**: the dual columns of the model as the bilevel presolve and the closed form left them, lowered by the sources of the oracle (`sd_dual_box`, `LambdaBoundOracle`). The reachability bound of the gated-network fingerprint is one more `DualBoundProvider`. Its preconditions are its own: the fingerprint (`certified()`), and a model with binary linking columns (`needs_binary_linking()`: its joint validity with the other representative bounds is proven for the class of the exact rows only), so the oracle hands it out to this builder alone and it reaches the dual columns only when the rows are built. It does NOT need the network to be the whole lower level: the seed proof below changes node columns only, and a follower row outside the network holds none. (Between 2026-12-10 and the review of the same day the builder asked for coverage here and not for implied binarity, which was the wrong way round.)

Until 2026-12-10 there were two builders. The structural one (implied binarity, reachability bound) dropped the complementarity pairs, because registering pairs switched off the generic MIP separators and the stock primal heuristics; the old comment "dropping complementarity is only sound when the zero-sum certificate holds" named the zero-sum gate as a condition of that. Since `BilevelAnnotations::sd_exact_rows` keeps the separators and the heuristics on next to the pairs, that reason is gone, the pairs are always registered, and the zero-sum gate is where its argument is: in the implied-binarity source. See "The rows next to the pairs" below for what this means for the capacity cut.

## Eager capacity-bound knob vs the lazy separator (from kkt_reformulation.h, enable_sd_exact_mode)

The eager knob was removed on 2026-10-25 (solver_options, Removed
options). The eager knob was not how the feature is meant to be used: no incumbent exists at BUILD time, and rather than stand up a second heuristic just to invent one, the tightening is done by SdCapBoundCuts during the search -- it reads mipdata.upper_bound, exactly the incumbent the existing heuristic stack (PADM, greedy, rounding) already produces, and re-emits a stronger row on every improvement. Measured: the lazy path alone closes 23 of 24 rndgraph-50/80 stems at 60 s, versus 21 for the eager knob fed a hand-supplied Z.

## Binarization certificate: adversarial review 2026-08-04 (from kkt_reformulation.h, leader_binarization_certified)

Each guard has a concrete counterexample (adversarial review, 2026-08-04; regression tests in beers/check/TestSdCertRefusal.cpp): a second UL row `sum y <= 0.5`, a fractional Phi = 0.5, and a linking box [0.4, 1] each let the old check fire and produce a wrong proven-"Optimal" or a false "Infeasible" on the default path.

A related latent bug in the Phi guard: Phi (the leader's cardinality budget, via find_leader_budget_row) was once conflated with Consensus::budget = floor(gate budget rhs), which is the FOLLOWER's resource budget (Lambda). Unrelated quantities that happen to look similar; the bug was masked in every tested instance because Lambda is always small relative to num_linking_variables, so the guard trivially passed either way.

## Laminar/TU essay behind the UL-row checks (from kkt_reformulation.h, leader_binarization_certified)

Integrality must hold over the WHOLE UL block on the linking vars, not just the one budget row: any touching row can cut the box+cardinality polytope and make every attainable vertex fractional (a second `sum y <= 0.5` beside `sum y <= 1` does exactly that -- binarizing then cuts off the true optimum while still reporting "Optimal"). But refusing on the mere EXISTENCE of further rows would be too blunt: nested integer budgets (`sum y <= 1` and `sum y <= 2`, or a global budget plus per-region budgets) keep every vertex integral. The certified class is totally unimodular by the standard laminar-family argument. Overlapping non-nested supports may still be TU (interval matrices), but laminar is the class certifiable cheaply -- refusing there is conservative, never wrong. A row mixing linking with pure-leader or follower columns couples y to coordinates whose vertex values need not be integral in y, hence the only-linking-vars leg.

Why the coefficient/rhs comparisons are exact (==), not eps-tolerant: data_.A/data_.a come straight from the MPS parse and no presolve rewrites them, so genuine unit rows compare exactly. An eps window would admit rows perturbed by up to nnz*eps in aggregate, and once that outgrows HiGHS's MIP feasibility tolerance (1e-6 -- reachable around 1000 nonzeros at a 1e-9 eps) a binding budget row silently loses one interdiction unit while still reporting "Optimal". Refusing the perturbed row costs only the sd-exact speedup. The [0,1] box check keeps its eps because an integer-typed column's bounds are rounded at the MIP feasibility tolerance, which absorbs a 1e-9 perturbation instead of accumulating it.

## Exact-SD-row validity essay (from kkt_reformulation.h, add_exact_sd_row)

(`add_exact_sd_row` and its `SdRowSpec` are gone since 2026-12-10; the single builder `enable_sd_exact_mode` emits the same row on this class. For a capacity row, with dual box `[0, M]` and coupling entry `+1`, its product column is the complemented one, `u_r = h_r (1 - x_r) >= 0` with the row `u_r - h_r + M x_r >= 0`: the columns and rows this essay is about. `M` is now the oracle's bound, the minimum of the reachability bound and the closed form, where it used to be the reachability bound alone.)

This is the brief's Stage A, implemented as an actual persistent row. Validity: at binary x_r, u_r = max(0, h_r - M_r*x_r) equals the true bilinear term h_r*(1-x_r) EXACTLY for any dual-feasible h_r <= M_r (not just the optimal one) -- brief Section 0. The leader objective (unchanged by the method) is proportional to sum w_v*a_v at the true follower optimum (zero-sum certificate); the row provides the floor that keeps the LP relaxation from reporting an artificially small sum, which is the "~HPR, nearly vacuous" weakness the whole effort targets. Never add a McCormick term for a row the provider left uncertified: an invalid M would cut off bilevel-feasible points silently ("never prune with an uncertified M"). Row direction/signs were verified empirically by random binary-x sampling against the brute-force/strong-duality tests (beers/check/TestSdBound.cpp, TestSdBruteForce.cpp).

Two more retained observations:

- The a_v coefficient is its LL objective weight w_v, not a hardcoded 1: phi(x) = sum_v w_v*a_v by definition. Every gated-network instance tested in that session happened to have w_v = 1 uniformly, which is why a hardcoded 1 was never caught empirically before the weight was threaded through explicitly.
- The bound-dual terms (+ sum lb_k*lambda_lb_k - sum ub_k*lambda_ub_k) are load-bearing: omitting them lets the LP satisfy stationarity "for free" through an untaxed slack (e.g. a_v's own redundant explicit upper bound, separate from its linking row), making the floor too weak to certify anything -- verified empirically (TestSdBound.cpp).

## McCormick coefficient vs column bound (from kkt_reformulation.h, add_exact_sd_row)

The COLUMN bound h_r <= M comes from the oracle (min over every certified source -- structural and closed form); the McCormick COEFFICIENT stays the provider's own M_r. They are not interchangeable: the envelope's exactness argument is stated for the M it was built with, so swapping a different number into the row would change the row, not just a bound. A tighter column bound only shrinks the domain the envelope must be exact over, which is always safe. (The compact form of this contract remains in the code.)

## CLOSED (2026-11-29, #182): the capacity bound composes with LL presolve's C1.d

Status: **closed positively.** The proof is in
[Joint validity of the representative dual bounds](#joint-validity-of-the-representative-dual-bounds-182)
below: the step-(i) exchange this section asks about only lowers `h_v` and
`mu_lb(a_v)`, so it never touches the C1.d pin `mu_ub(a_v) = 0`, and steps
(ii)-(iv) hold at every optimal dual. The eager knob it guarded is already
deleted, so nothing changes in the code. The history below is kept as the
record of what was open and why the default stayed on; it was written as
"OPEN (2026-08-26) ... UNSETTLED, default deliberately left ON".

### The question

LL presolve rule C1.d (`ll_presolve.h`, `apply_dominated`) pins a follower
bound's multiplier to 0 -- EITHER side, `mu_ub_j` for a dominated upper bound
and `mu_lb_j` for a dominated lower one -- when the bound is already implied by
a SINGLETON lower-level row, on the strength of a DUAL SHIFT: whenever the
bound is active the witness row `r` is tight, so `lambda_r' = lambda_r + mu/|a|`
with the multiplier at 0 is an equally optimal dual. That is an "there EXISTS an
optimal dual with property P" claim. Everything below applies to both sides: the
stand-down under the eager capacity-bound knob was `witness_ubs_final`, which
gated the whole of `apply_dominated` (both removed 2026-10-25).

The capacity bound is also an existential claim, of a
different shape: for every `y` with `phi(y) <= Z` there is an optimal follower
dual with `h_v <= w_v + phi(y)*max(outdeg(v)/Lambda, 1)`.

Two independent "SOME optimal dual satisfies ..." claims do not compose into
"SOME optimal dual satisfies BOTH" for free. And they DO meet in practice: on
the gated-network family C1.d's witness rows ARE the node cap rows the capacity
bound tightens -- measured 22 of 22 pins on `rndgraph-25_3-3-3_001`.

### Why the reachability bound is fine and this one is not obviously fine

The reachability bound `M_v = W(R(v))` composes with C1.d for a specific
reason, not by luck: its certificate is a PRIMAL DOMINANCE argument (shrink
`a_w` on the reachable set), and C1.d does not change the follower's feasible
set at all -- the ub it drops is implied by the witness row at every leader
point, so the reduced follower LP `P'` is `P` minus a redundant constraint.
A primal argument over an unchanged feasible set re-derives on `P'` verbatim,
which gives "dual optimal face of `P'` intersect `{h_v <= M_v}` non-empty".
That is the composition, and it is a proof.

(Note this is also why "the reachability bound is globally valid" -- as
`dual_bound_provider.h` used to say -- is the wrong justification: it is not
globally valid. `gated_network_structure.h` states it at SOME optimal dual,
for every `y` in the tree. The re-derivation is what does the work.)

### The argument that it probably DOES compose (unproved)

1. C1.d leaves the follower's feasible set unchanged, hence leaves `phi(y)`
   unchanged, hence leaves the condition `phi(y) <= Z` and the leader region it
   carves out unchanged. So the capacity bound's PRECONDITION is unaffected.
2. The capacity derivation's step (i) reads `a_v`'s stationarity row as
   `h_v <= w_v + out_v`, which already presumes no `a_v` UPPER-bound dual term
   is present. Pinning `mu_{a_v} = 0` makes that literally true rather than
   implicitly assumed, so C1.d can only help step (i).
3. Steps (ii)-(iv) are about arc duals and the follower budget row and never
   mention `mu_{a_v}`.

### What would close it

The gap is step (i)'s "WLOG one of `h_v` and the `a_v` lower-bound dual is
zero". That is a MOVE ALONG THE DUAL OPTIMAL FACE. C1.d has already restricted
attention to the sub-face `{mu_{a_v} = 0}`, and the argument does not show the
move is still available there. To close this, show either

* that the `h_v` / lb-dual exchange in step (i) preserves `mu_{a_v} = 0` (it
  plausibly does -- the exchange touches only `a_v`'s stationarity row and
  `mu_{a_v}` sits in that same row with a fixed sign -- but this needs writing
  out), **or**
* the same thing the reachability bound has: a primal-side certificate for the
  capacity bound, which would then re-derive on `P'` for free.

A counterexample would equally settle it. None has been found; the
`bilevel_sd_capacity_bounds` path is mutation-checked end to end
(`BEERS_SD_CAPBOUND_MUT`, bites at 0.7/0.5), and no objective disagreement has
ever been observed on the family.

### The decision, and why the two knobs are treated differently

* **The eager capacity-bound knob (default OFF; removed 2026-10-25): C1.d STOOD DOWN.**
  Wholesale, and deliberately over-conservative -- it does not ask whether the capacity
  provider is certified or whether it reaches a witness row. The knob is an
  experiment knob whose real deployment is the lazy path, so the cost is only
  paid in experiments, and the guard is trivially auditable.
* **`bilevel_sd_capacity_bounds` (default ON): C1.d IS NOT STOOD DOWN.** Standing it
  down would forfeit C1.d's `pairs_removed` on every interdiction instance --
  the largest measured win in this line of work (+9 solved). Trading a measured
  win of that size for an unfalsified, argued-against hazard is the wrong side
  of the bet.

**The asymmetry is reasoned, not an oversight.** Do not "restore symmetry" in
either direction without either closing the question above or producing a
counterexample. If the question is ever closed POSITIVELY, the eager guard can
be dropped too; if it is closed NEGATIVELY, the lazy default has to go and the
+9 has to be re-measured without C1.d on that family.

# Joint validity of the representative dual bounds (#182)

Written 2026-11-29 for issue #182. Several follower dual bounds are only
REPRESENTATIVE-valid: at every leader point *some* optimal follower dual
satisfies them. The code imposes several of them at once (the column bound
`min(M_v, closed form)` on `h_v` in the exact rows' builder, `min(M_v, M'_v)` in
the capacity cut, the C1.d zero pins next to both). Separate existence
arguments do not combine for free; this section proves that the
combinations the code can build do combine. Each statement is marked
**proven** or **open**.

## Setting

Fix a leader point `x` in the box (with the linking `y` binary in the exact-SD
class). The follower LP after the bilevel presolve, in MAX convention, is

    P(x):  max dl'z  s.t.  D z <= b - C x  (rows r),  l <= z <= u.

Rows that the bilevel presolve flipped to `=` (C1.b forced rows, C1.c
positive pins) are kept with their ORIGINAL sense `<=` here; the flip
certificates say that this LP has the same optimal value and that its
optimal duals (with `lambda_r >= 0`) are optimal duals of the flipped LP. So
every dual constructed below is admissible in the KKT model. Let `L*(x)` be
the set of optimal duals `(lambda, mu_lb, mu_ub)` of `P(x)`:

    sum_r D_rj lambda_r + mu_ub_j - mu_lb_j = dl_j   (every follower column j),
    lambda_r >= 0 (instance '<=' rows), mu >= 0,
    dual objective (b - Cx)'lambda + u'mu_ub - l'mu_lb = val P(x).

Every restriction the bilevel layer imposes on the dual block is an UPPER
bound (a zero pin is the upper bound 0), with one exception: the C1.e
empty-D pin `lambda_p := [0, 0]` also raises the lower bound of a free
equality-row dual to 0. That coordinate occurs in no stationarity row (see
the C1.e bullet below), so the exception does not interact with the other
restrictions. Joint validity at `x` means: `L*(x)` meets the box of all of
them at once.

**Penalty characterisation (proven, LP duality).** For `P(x)` feasible and
bounded, `L*(x)` meets `{lambda_r <= U_r, mu_k <= U_k}` iff the LP that
relaxes each bounded row by an elastic `s_r >= 0` with objective cost `U_r`
(and each bounded variable bound by an elastic with cost `U_k`; cost 0 drops
the row or the bound) has the same optimal value as `P(x)`: its dual is the
dual of `P(x)` intersected with the box. This is the test the #182 harness
ran (see "Evidence" below).

## Four kinds of restriction

* **Universal (G)**: holds at every dual in `L*(x)` (or in `L*(x)` intersected
  with other restrictions of this list that hold at the final certificate).
  C1.b dead rows and bound releases (the row or bound is slack at every
  feasible point, so complementary slackness forces 0); the C1.c zero pins
  (interval FBBT on the stationarity system, given the committed pins);
  the capacity derivation's steps (ii)-(iv) (below).
* **Downward operator (D)**: a map `T` from `L*(x)` to `L*(x)` with
  `T(d) <= d` componentwise, changing only its own coordinates, such that
  `T(d)` satisfies the operator's bounds. Applies to EVERY optimal dual.
  The closed form (`lambda_bound_derivation.h`), the capacity step (i), and
  the C1.a opposite-side zero of a duality-fixed variable. C1.a
  (`LLPresolve::duality_fixing`, MAX convention) fixes the follower column
  `z_j := l_j` when `dl_j < 0`, `l_j` is finite, every coefficient `D_ij` of `j` in the `<=`-form LL rows is
  `>= 0` and `j` touches no LL equality row, and it zeroes `mu_ub_j`. Every
  row of `j` is then an instance `<=` row, so `lambda_i >= 0` (rows that a
  later rule flips to `=` keep their original sense here, see above), and
  stationarity of `j` gives
  `mu_lb_j - mu_ub_j = sum_i D_ij lambda_i - dl_j >= -dl_j > 0`. So
  `mu_ub_j` is the smaller of the two, and lowering both by
  `delta = mu_ub_j` sets the pinned side `mu_ub_j` to 0 and leaves
  `mu_lb_j > 0`. Stationarity holds (only `mu_ub_j - mu_lb_j` enters), and
  the objective changes by `(l_j - u_j) delta = 0` because `j` is fixed,
  `l_j = u_j`. The mirror case (`dl_j > 0`, every `D_ij <= 0`, finite
  `u_j`, `z_j := u_j`)
  gives `mu_ub_j - mu_lb_j >= dl_j > 0` and zeroes `mu_lb_j`, the side C1.a
  pins there.
* **Upward shift (U)**: C1.d. Moves `mu_j` of a dominated bound into its
  witness `lambda_w` (`lambda_w += mu_j/|a|`, `mu_j := 0`). Applies to every
  optimal dual (`ll_presolve.h`, `apply_dominated`); different pins use
  different witness rows and different `mu` columns, so the shifts are
  independent.
* **Existence seed (S)**: a bound that is only proved to hold at SOME optimal
  dual, with no operator. The reachability bound `M_v = W(R(v))`.
* (The C1.e empty-D pin sets a coordinate that occurs in no stationarity row
  and contributes 0 to the optimal objective; it is independent of every
  other restriction and is left out below.)

**Composition lemma (proven).** Start from a dual `d0` in `L*(x)` that
satisfies the seed's bounds and the U pins. Apply the D operators in any
order. Each operator maps `L*(x)` into itself and is defined at every optimal
dual, so it applies to the current point. After operator `T_k` its bounds
hold; every later operator only lowers coordinates, so `T_k`'s upper bounds,
the seed's upper bounds and the U pins (upper bound 0, never undercut because
the operators keep the sign constraints) still hold. The final point lies in
`L*(x)`, so the universal restrictions hold too. Hence one optimal dual
satisfies everything.

The two places where this needs more than bookkeeping are where an UPWARD
shift meets an upper bound: the seed must be valid together with the U pins,
and no D operator may need a coordinate that a U pin fixes to be positive.

## The closed form is a downward operator (proven)

For a closed-form row `r` (singleton on column `j`, coefficient `a > 0`,
guards of `lambda_bound_derivation.h`) and any `d` in `L*(x)` with
`a lambda_r > dl_j`: stationarity of `j` and the guards (`D_ij >= 0` on every
row of `j`, no free dual among them, `mu_ub_j >= 0`) give
`mu_lb_j = sum_i D_ij lambda_i + mu_ub_j - dl_j >= a lambda_r - dl_j > 0`.
Lower `lambda_r` by `delta = lambda_r - dl_j/a` and `mu_lb_j` by `a delta`:
stationarity of `j` holds, no other stationarity row contains `lambda_r`,
`mu_lb_j` stays `>= 0`, and the objective changes by
`-(b_r - C_r x) delta + l_j a delta <= 0` (`l_j = 0`, `b_r - C_r x >= 0` on the
box), so the point stays optimal. Only `lambda_r` and `mu_lb_j` move, both
down. Several closed-form rows on the same column compose by the lemma (the
forcing step for row `r'` uses only nonnegativity of the other terms).

## The capacity bound: step (i) is a downward operator, steps (ii)-(iv) are universal

On the gated-network class (`gated_network::detect`, exact-SD row active) the
stationarity row of a node column `a_v` reads
`h_v + in_v - out_v + mu_ub(a_v) - mu_lb(a_v) = w_v`, with `in_v`, `out_v` the
sums of the edge-row duals where `v` is head or tail.

* **(i) (proven, D).** If `h_v > 0` and `mu_lb(a_v) > 0`, lower both by their
  minimum: stationarity holds, the objective changes by
  `-(1 - y_v) delta + 0 <= 0`. Afterwards one of them is 0, so
  `h_v <= w_v + out_v`. It touches only `h_v` and `mu_lb(a_v)`; in
  particular it never touches `mu_ub(a_v)`, the coordinate C1.d pins.
  Neither column carries a lower bound above 0 that the move could cross:
  `detect` refuses the structure when a row touching a node or gate column
  is not `<=` in the model it reads, whose senses are those after the LL
  presolve's flips, so no cap row was flipped by C1.b or C1.c, and the
  lower bound of every dual column is its sign constraint, except the C1.e
  pin, which needs a row without follower columns.
* **(ii)-(iii) (proven, G).** A gate column `g` occurs only in its edge rows
  and the budget row (`detect` rejects anything else), so its stationarity
  gives `sum_{e gated by g} q_e <= p + t_g` (`p` the budget dual, `t_g` the
  gate's upper-bound dual). Hence `out_v <= outdeg(v) p + sum_g t_g`, also
  when several out-arcs of `v` share a gate.
* **(iv) (proven, G).** Every optimal dual has
  `Lambda p + sum_g u_g t_g <= phi(x)` because every other term of the dual
  objective is `>= 0`: cap rows `h_v (1 - y_v) >= 0`, edge rows have rhs 0,
  node and gate lower bounds are 0, upper-bound terms are `>= 0` (a gate
  with `u_g = inf` has no `t_g`, so its term `u_g t_g` is absent and
  `t_g = 0` in (ii)-(iii)), the idle columns of the budget row contribute
  `u_c mu_ub_c - l_c mu_lb_c = u_c mu_ub_c >= 0` (absent when
  `u_c = inf`), and the LL rows outside the gated block (rhs 0, no
  leader entry: `gated_network_covers_lower_level`, which
  `publish_capbound_links` requires) form a separate block whose optimal
  dual value is its primal value 0. The idle-column term needs `l_c = 0`, and
  the separate block needs the budget row to be the only LL row of every idle
  column; `gated_network::detect` refuses every idle column that breaks
  either condition since #183 (its third condition, `dl_c <= 0`, is used by
  the strategy-value cuts, not here). With `u_g >= 1` and the code's
  `Lambda` (= `floor` of the rhs, capped at 64) `<=` the true rhs,
  `out_v <= max(outdeg/Lambda, 1) phi(x)`.

**The idle-column gap of (iv) (single-source, closed by #183).** Before
#183, `detect` accepted any non-gate unit column in the budget row. A column
`c` with `l_c > 0` contributes `-l_c mu_lb_c`, and stationarity of `c` (its
only LL row is the budget row) gives `mu_lb_c = p + mu_ub_c - dl_c`
(`= p + mu_ub_c` when `dl_c = 0`). So the coefficient of `p` in the dual
objective is `Lambda - l_c`, not `Lambda`, and (iv) fails. The #182 harness found
optimal-face violations of the capacity cut on such an instance (3 nodes,
5 edge rows, 4 gates, budget `G0+G1+G2+G3+IDLE <= 4`, `IDLE` fixed at 3),
and the same instance gave a wrong optimum through the strategy-value cuts
(issue #181). This was a validity gap of the capacity bound on its own, not
a combination effect. #183 closed it in the detector, which both the
strategy-value cuts and the capacity cut read: an idle column is accepted
only with `l_c = 0`, `dl_c <= 0` and the budget row as its only LL row (the
paragraph on issue #181 near the top of this file). On the eight fuzz
instances where the capacity cut had produced a wrong optimum
(`gatedidle{39,45,50,64,84,94,95,111}`), `detect` now refuses the structure,
no capacity link is published, and all eight solve to the brute-force
optimum, with and without the strategy-value cuts (checked on the #184 tip,
2026-11-29).

## The reachability bound is a seed that survives C1.d (proven)

Let `P'(x)` be `P(x)` without every bound whose `mu` C1.d pins (each is implied
by its witness row, which stays, so the feasible set is unchanged). Relax every
cap row by an elastic `s_v >= 0` with cost `M_v = W(R(v))`. Given a feasible
point `(a, x_g, s)` of the relaxed LP, set `S_w = sum_{v : w in R(v)} s_v` and
`a'_w = max(0, a_w - S_w)`, gates unchanged. Then:

* edge row `a_h <= a_t + x_g`: an arc `t -> h` puts `h` in every `R(v)` that
  contains `t`, so `S_h >= S_t` and `a'_h <= max(0, a_t - S_t) + x_g = a'_t + x_g`;
* cap row of `w`: `S_w >= s_w`, so `a'_w <= max(0, 1 - y_w) = 1 - y_w`;
* budget and unrelated rows do not contain node columns; `0 <= a' <= a`;
* objective loss `sum_w w_w (a_w - a'_w) <= sum_w w_w S_w = sum_v s_v M_v`.

So the relaxed LP has the value of `P'(x)` for all nodes AT ONCE, and the
penalty characterisation gives an optimal dual of `P'(x)` with
`h_v <= M_v` for every `v`. An optimal dual of `P'(x)` is an optimal dual of
`P(x)` with every C1.d `mu` equal to 0. This is the seed `d0`.

## The combinations the code builds

| combination | where | verdict |
|---|---|---|
| reachability + closed form on the same `h_v` | `enable_sd_exact_mode` column bound | **proven**: the closed form fires only on cap rows of nodes that are never a tail (`col_neg = 0`), where `R(v) = {v}` and both bounds equal `w_v`; the seed already satisfies it, and the operator covers it anyway |
| reachability + capacity on the same `h_v` | capacity cut, `min(m_installed, cap)` | **proven** (seed, then step (i)); step (iv) uses the idle-column conditions that `detect` enforces since #183 |
| reachability on `h_v` + capacity or closed form on another `h_w` | whole SD block | **proven**: the composition lemma with seed = reachability on `P'` |
| any of the above + C1.d pins on `mu_ub(a_v)` | facts table, SD block | **proven**: the seed is derived on `P'`; step (i) and the closed form never raise a pinned `mu` |
| closed form + closed form on the same column | facts table | **proven** (operator) |
| closed form + C1.d on the same witness row | `apply_dominated`, `absorption_certified` | **proven**: apply the C1.d shifts first, then the closed-form operator. `absorption_certified` (the shifted dual already meets the closed form) is therefore sufficient but not needed. The argument covers only witness bounds that the closed form stamps as representative-valid, so `absorption_certified` stays as a guard |
| closed form + C1.d lower-bound side | facts table | **proven** disjoint: an lb witness has a negative coefficient, so the closed form declines every row of that column |
| any + C1.a, C1.b, C1.c, C1.e pins | facts table | **proven** (universal, downward or independent, given each rule's own certificate) |
| any + lambda-probe pins, C3 and C5 in HPresolve, HiGHS propagation | tree, presolve | **proven**, for two different reasons. The lambda-probe pins, C3 and propagation are valid for every feasible point of the current model, so they hold at the constructed certificate. C5 is an existence argument (it maps every feasible point of the model it runs on to one with the released `lambda` at 0); it is sound here because of the order: it runs in HPresolve on the model that already carries every restriction above, so the image of a certificate still satisfies them. When this was written C5 never met the capacity cut, because it needs complementarity pairs and the exact-SD model had none. Since 2026-12-10 that model has pairs and C5 can run on it. No proof covers C5 next to the capacity cut, and since issue #417 the capacity-cut guard switches it off on models with capacity links: see "The pair features next to the capacity cut (#417)" |
| any + strategy-value cuts | root and tree cuts | **proven**: they involve primal columns only and hold at every bilevel-feasible point (given #181) |
| capacity cut + HiGHS reductions on the exact-SD model (presolve dual reductions, symmetry handling, restart presolve) | presolve, tree, restarts | **proven** for every reduction that runs, under the assumptions of "Status for the paper": at the default `mip_lifting_for_probing=-1` the capacity-cut guard leaves only presolve reductions of the classes (V) and (P), and the tree-side restrictions are of the kinds listed; the rest is switched off on this class, not proven: see the next section |

The verdicts are conditional on each rule's own single-source certificate
(C1.a-C1.e as stated in `ll_presolve.h` and `ll_presolve_spec.md`), which #182
did not re-prove except for the closed form, the reachability bound and the
capacity bound.

## The capacity cut composed with HiGHS reductions (#182)

The capacity cut is optimality-valid: at a leader point with `phi(x) <= Z`
it holds at SOME optimal follower dual (the one step (i) produces), not at
every one. HiGHS reductions that keep only some optimal points by an
objective or dual argument could, in principle, keep only points at which
no such dual exists. This section proves that the composition holds when
every reduction belongs to one of the classes below, lists which HiGHS
reductions belong to them, and states what is not covered. Arithmetic is
exact throughout; HiGHS's tolerances are not modelled.

### Setting

`M` is the exact-SD KKT model as the bilevel layer builds it (after the
bilevel presolve, with every dual restriction of the previous sections, the
static McCormick rows, the SD row and, with `bilevel_strategy_value_cuts`
on, the strategy-value cuts). A point of
`M` is a tuple `t = (x, z, d)`: the leader columns `x` (with the linking `y`
binary), the follower primal columns `z`, and the dual block `d` (every
`lambda` and `mu` column and the McCormick columns `u_v`, `u_sd_v` in
`enable_sd_exact_mode`). Its primal part is `pi(t) = (x, z)`. `Opt` is the set
of primal parts of the bilevel optima: `x` an optimal leader point and `z`
an optimal follower response; `phi*` is the follower value at an optimal
leader point (the same at every one, see (C1)). For a link `v` let `m_v` be
its installed McCormick coefficient (`m_installed`) and
`cap_v(phi) = w_v + phi max(outdeg_v/Lambda, 1)`. For `p` in `Opt` and a
set `L` of links

    Q(p) = { t in M : pi(t) = p,  h_v <= min(m_v, cap_v(phi*)) for every link v in L }.

`L` is the set of links on which the separator can still emit cuts: at the
start every published link, after a presolve round the links that
`remapCapBoundLinks` keeps (all three columns identity-mapped). Links are
only dropped (the transformed flags of the postsolve stack are never
cleared), and dropping a link only enlarges `Q(p)`.

**(C1) Certificate (proven).** In the exact-SD model every point at a
binary `y` is an optimal primal-dual pair: `h_v <= M_v` (column bound)
gives `u_v >= h_v (1 - y_v)`, so the SD row gives `dl'z >= ` (dual
objective of `d`) `>= val P(x) >= dl'z`, by weak duality for the follower
LP as the model writes it, which has the value of `P(x)`. Hence `z` is an
optimal response, `d` is an optimal dual of that LP, and
`u_v = h_v (1 - y_v)` at every node. The capacity path is published only
for zero-sum models without leader objective terms (`publish_capbound_links`
needs `zero_sum_interdiction_certificate().ok` with a positive ratio and no
`cu`), so the objective of every point of `M` is `obj_ratio * phi(x)`. A
point of `M` is therefore optimal for `M` exactly when its primal part lies
in `Opt`.

**(C2) Every optimal primal part has a representative (proven).** For `p`
in `Opt`, `Q(p)` is nonempty, for every `L`. At the optimal leader point `x` of `p` the
previous sections give one optimal dual in `L*(x)` that satisfies every
dual restriction of `M` and, by steps (i)-(iv) at `phi(x) = phi*`,
`h_v <= min(m_v, cap_v(phi*))`. With `u_v = h_v (1 - y_v)` and the `z` of
`p` this is a point of `M`: the primal rows involve `(x, z)` only and hold
because `p` is bilevel feasible; the stationarity rows, sign constraints
and dual pins involve `d` only; the McCormick rows involve `u, h, y` only
and hold because `h_v <= M_v`; the SD row has no leader column (its
leader dependence is carried by the `u_v`, and the other LL rows have no
leader entry, `gated_network_covers_lower_level`) and holds with equality because
`dl'z = phi*` equals the dual objective of an optimal dual.

**(C3) Every capacity cut holds on every `Q(p)` (proven).** A cut emitted
at incumbent value `Z` reads `u_v - h_v + m y_v >= 0` with
`m = min(m_v, cap_v(Z))`. `Z` is the follower value of the incumbent, a
point of `M`, so `Z >= phi*` by (C1), and `cap_v` grows with its argument. At a point of `Q(p)`, `u_v = h_v (1 - y_v)` (C1), so the cut reads
`y_v (m - h_v) >= 0`, which holds because `h_v <= min(m_v, cap_v(phi*)) <= m`.
After a presolve the separator emits the cut only on links whose three
columns are identity-mapped (`remapCapBoundLinks`), so the cut constrains the
same original columns.

### Reductions as restrictions

Each presolve step either transforms the model without changing the set of
original points it represents (substitution through an equation, the
probing substitution of a column by an affine function of a binary,
aggregation, column merges, scaling, removal of a redundant row; the
postsolve stack maps back) or imposes a restriction, a constraint on the
original columns (a bound, a fixing, a changed row). Let `S` be the set of
points of `M` that the current model represents, and let `W` be a set of
tracked points, `W` inside `S` and inside the union of the sets `Q(p)`,
`p` in `Opt`. The property that carries the argument is

* **(E)** for every `p` in `Opt` with a point of `S` above it
  (`pi(t) = p` for some `t` in `S`), `Q(p)` meets `W`, and
* **(N)** `W` is nonempty.

(E) is the precise form of "the kept optimum's primal part still admits the
representative dual". `M` with `W` = every `Q(p)` satisfies (E) and (N) by
(C2). The tracked set is needed because a presolve reads more than its
model: the clique table and the implications (at a restart, those of the
round before, which may derive from cuts that have left the LP) and the
cutoff (`extractObjCliques` under the upper limit). The search prunes
against a limit (`optimality_limit`, `upper_limit`; see
`computeNewUpperLimit`) that lies below the incumbent value: by the
feasibility tolerance (for an integral objective, by rounding to the next
smaller objective value), or by the MIP gap tolerances `mip_rel_gap` and
`mip_abs_gap`, whichever gives the smaller limit. "While the limit is above the optimum"
below means: while this limit exceeds the optimal objective value. A
presolve restriction is **safe** if it belongs to one of two classes:

* **(V)** it removes no point of `W`: a reduction valid for every point
  that satisfies what it reads (rows, bounds, cliques, implications) when
  the points of `W` satisfy all of that, and a cutoff-based reduction
  while the limit is above the optimum (the points of `W` have the optimal
  objective by (C1)).
* **(P)** it is a constraint on primal columns only, and the reduced model
  still contains an optimal point of the model it read. Any justification
  qualifies, existence-based ones included.

**Lemma 1 (proven).** Let `S` and `W` satisfy (E) and (N). A safe
restriction gives `S'` and `W'` = the points of `W` that satisfy the
restriction, with (E) and (N), and `W'` contains every point of `W` whose
primal part satisfies the restriction. (Within a presolve round `L` is the
set of links kept at the end of the round; (E) for the links at the start
implies (E) for this smaller set.)

*Proof.* (V): `W' = W`, and `S'` lies in `S`, so (E) and (N) carry over.
(P): `S' = S` intersected with a set of primal parts `K`, and `W'` is `W`
intersected with the same set, so a point of `W` whose primal part lies in
`K` lies in `W'`. If `p` in `Opt` has a point of `S'` above it, then `p`
lies in `K` and has a point of `S` above it; (E) gives a point of `Q(p)` in
`W`, whose primal part `p` lies in `K`, so it lies in `W'`. For (N): by (N)
and (C1) the optimal points of `S` are the points of `S` above `Opt`; the
reduced model keeps one of them, above some `p` in `Opt` and `K`, and (E)
for `S'` gives a point of `W'`. ∎

**Lemma 2 (one round of the search, proven).** Let `B` be the model at the
start of a search round (its rows and global bounds, without cuts), and let
`W` be a set of points of the sets `Q(p)`, `p` in `Opt`, that satisfy every
constraint in force at the start of the round: the rows and bounds of `B`,
the cuts and conflicts in the pools, the clique table and the implications.
If every restriction the round applies is of a kind listed in "Tree-side
restrictions" below, then, while the limit is above the optimum, no
restriction of the round removes a point of `W`: the capacity cuts by
(C3); the strategy-value cuts because they hold at every bilevel-feasible
point (given #181), which every point of `M` is by (C1); the restrictions
valid for every point of the system they are derived from because the
points of `W` satisfy that system (induction over the round, which also
covers the cliques, implications and conflicts the round adds); the
cutoff-based ones because the points of `W` have the optimal objective.
Hence a node that contains a point of `W` is not pruned while the limit is
above the optimum. ∎

No closure condition inside the reduced model is needed: a cut row that a
restart presolve transformed, and every row derived from it, holds on the
points tracked by the Theorem below because it is a row of the presolved
model that contains them, so no step (i) move of the reduced model is
required.

**Theorem (proven, under the assumptions listed in "Status for the
paper").** If every presolve reduction (initial and at every restart) is
safe and every tree-side restriction is of a kind listed below, then the
search keeps a point of some `Q(p)`, `p` in `Opt`, in an open node while
the limit is above the optimum. So the search does not end before its
incumbent is within the gap tolerances (and the feasibility tolerance) of
the bilevel optimum: the solver's usual guarantee, not exact optimality
when the gap tolerances are positive. This holds with the capacity cuts in
both orders at a restart. The limit never increases, because the incumbent
only improves; so a restriction valid under an earlier limit stays valid
under every later one. Once the limit is at or below the optimum, the
incumbent is already within the tolerances; nothing more is claimed.

*Proof.* Write `B_k`, `W_k` for `B`, `W` of round `k`. The claim is that
every round starts with (N') `W_k` nonempty and (E') every `p` in `Opt` with
a point of `B_k` above it has a point of `Q(p)` in `W_k`.

Round 0: the initial presolve reads `M` with `W` = every `Q(p)` (C2); what
else it reads (the clique table and implications it builds from the rows,
and a cutoff if an incumbent exists already) is covered by (V). Lemma 1
gives `B_0` and `W_0` with (E) and (N). The constraints in force at the
start of the round besides `B_0` are the clique table and implications of
that presolve, which `W_0` satisfies because they are derived from what the
presolve read while the limit is above the optimum, and the
strategy-value root cuts, which hold on every `Q(p)`; so (N') and (E')
hold.

Round `k` to `k+1`: by Lemma 2, `W_k` survives the round while the limit is
above the optimum. At a restart (`HighsMipSolverData::performRestart`) the
restart presolve reads `T_r`: `B_k` with the round's global bound changes
and the cuts in the LP appended as rows (`appendCutsToModel`), together
with the carried clique table and implications and the cutoff. Every one
of these was in force at the start of the round or was applied during it,
so `W_k` lies in `T_r` and satisfies all of them. `(T_r, W_k)` has (E): a
`p` in `Opt` with a point of `T_r` above it has one in `B_k`, hence by (E')
a point of `Q(p)` in `W_k`; and (N). Lemma 1 carries (E) and (N) through
the restart presolve, which acts on the cut rows like on any row (cut
before reduction), to its result `T''` with `W''`, and `W''` contains every
point of `W_k` whose primal part satisfies the presolve's (P)
restrictions. At the end of the presolve the surviving cut rows leave the
matrix and go to the new cut pool as ordinary cuts, in presolved form
(`HPresolve::run`, `HighsPostsolveStack::removeCutsFromModel`); the model
of round `k+1` is `B_{k+1}`, which contains `T''` and may be larger. Now
let `p` in `Opt` have a point of `B_{k+1}` above it. `B_{k+1}` lies in
`B_k` (assumption (A4)), so `p` has a point of `B_k` above it and, by
(E'), a point `q` of `Q(p)` in `W_k`. `p` satisfies the (P) restrictions of
the restart presolve, because they are bounds of `B_{k+1}` and `p` has a
point there; so `q` lies in `W''`. Hence `q` satisfies the rows and bounds
of `B_{k+1}`, the returned cuts (rows of `T''`), every constraint
carried over from round `k`, and the cliques and implications that the
restart presolve adds itself, which are derived from what it read (class
(V) on `W''`; the cutoff-based ones while the limit is above the optimum,
as in round 0); so `q` lies in `W_{k+1}` (the points of the
sets `Q(p)` that satisfy what is in force at the start of round `k+1`),
which gives (E') for round `k+1`. (N') follows from (E') and the optimal
point that `T''`, and hence `B_{k+1}`, contains. After the restart the
separator re-emits its cuts on the remapped links (reduction before cut),
and (C3) covers them in round `k+1`. ∎

### Tree-side restrictions

The Theorem needs every restriction of a search round to be of one of the
kinds Lemma 2 uses. The list below is taken from the code paths that can
act on an exact-SD model with published links; it was assembled by reading
the main components, not by tracing every call site, so its completeness is
assumption (A5) below. When this list was written the exact-SD model
registered no complementarity pairs, so every feature that needs pairs did
not act. Since 2026-12-10 the pairs are registered next to the rows; the
pair features act and are classified in "The rows next to the pairs"
below, which this list must be read together with.

| restriction | where | kind |
|---|---|---|
| branching | `HighsSearch` | on integer columns only (the leader's); pair and row branching need pairs. A partition, not a restriction |
| node and global domain propagation over rows, cut pool, conflict pool, cliques and implications | `HighsDomain`, `HighsCliqueTable`, `HighsImplications` | valid for every point of the system it reads |
| conflict analysis on infeasibility | `HighsConflictPool` | valid for every point |
| objective propagation, reduced-cost fixing, conflicts from the cutoff | `HighsDomain`, `HighsRedcostFixing` | cutoff-based |
| root probing and clique-table work | `HighsMipSolverData` | valid for every point |
| analytic-centre fixing (a column whose analytic centre of the LP relaxation lies on a bound is fixed there) | `HighsMipSolverData::finishAnalyticCenterComputation` | valid for every point of that LP relaxation in exact arithmetic (the analytic centre lies in the relative interior); it uses a tolerance |
| tableau, path-aggregation and mod-k cuts, clique and implied-bound cuts | `HighsSeparation`, `HighsCliqueTable`, `HighsImplications` | valid for every point of the system they read (the generic separators run under the annotation `sd_exact_rows`). The tableau, path-aggregation and mod-k separators all build their cut from a homogeneous aggregation `sum_i w_i (a_i x - s_i) = 0` of LP rows with their slack columns (`HighsLpAggregator::addRow`) and pass it with right-hand side 0 to `HighsCutGeneration::generateCut`, which substitutes every slack through `HighsTransformedLp` with its GLOBAL bounds (`HighsLpRelaxation::slackLower` / `slackUpper` read the global domain's row bounds) and every column through global bounds and global variable bounds. The path and mod-k separators also read the LP's own row bounds, which carry node-local row pins (`HighsPathSeparator.cpp:31-50` to classify rows, `HighsModkSeparator.cpp:98-122` to set up the mod-k system that chooses the weights), but those reads only choose WHICH aggregation is tried; the cut's validity rests on the global slack bounds alone. Checked for issue #436 (#434): not a gap. The slack readers are load-bearing for all three |
| capacity cuts | `SdCapBoundCuts` | (C3) |
| strategy-value cuts | root cuts of the bilevel layer | valid at every bilevel-feasible point |
| complementarity cuts, bound-product cuts, node-cut globalization, lambda probing, pair probing and pair reduced-cost tightening, complementarity propagation, dual clean-up, pair restarts | `bilevel_*` features | act since 2026-12-10; classified one by one in "The pair features next to the capacity cut (#417)" |
| symmetry handling | `HighsSymmetries` | off on this class (guard) |
| primal heuristics (HiGHS's rounding, diving, feasibility jump, RENS/RINS sub-MIPs; the bilevel greedy, rounding, PADM, dual-vertex searches, root overlay) | `HighsPrimalHeuristics`, `beers/core` | submit solutions through `trySolution`, which change the incumbent and so the limit; the dives and neighbourhood searches also add conflicts from infeasible local domains to the worker conflict pool (conflict analysis, valid for every point); `rootReducedCost` applies lurking reduced-cost bounds in a local copy of the global domain and, when propagation refutes the lurking bounds applied so far at cutoff value `c`, adds the conflict and raises the global lower bound on the objective to `c`: every point with objective below `c` satisfies those bounds, so no such point exists (valid for every point of the system read; cutoff-based where propagation uses the limit). It changes no global column bound. A search for global-domain bound changes in `beers/forked/mip`, `third_party/highs/highs/mip` (where `HighsPrimalHeuristics` lives) and `beers` found no other in the heuristics |
| sub-MIPs | `HighsPrimalHeuristics::solveSubMip` | see "Sub-MIPs" below |
| parallel tree (`-j > 1`): worker global-domain changes merged into the global domain, and every other exchange between workers | `TreeSearchDriver::syncGlobalDomain` and the channels of "The parallel tree next to the capacity cut (#434)" | **proven** (#434): each change comes from one of the kinds above in a worker, and the argument holds for every point of `W`, so facts from different workers merge |

### Which HiGHS presolve reductions are safe

Without complementarity pairs the fork's blanket ban of dual reductions does
not act on its own (with the pairs registered, since 2026-12-10, it does,
and the guard's ban adds nothing to it at those sites). The classification, by the support of the restriction
and not by the reasoning behind it:

* **Valid for every point (V)**, the reductions HPresolve also runs under
  complementarity, where it relies on the same property: empty, singleton,
  redundant and forcing rows; doubleton and singleton handling of genuine
  equations; bound tightening from the honest row sides (at a restart also
  explicit bounds from cut rows); substitution of an implied free column
  through an equation (`singletonCol`, `aggregator`); the probing
  substitutions (`applyConflictGraphSubstitutions`: a column fixed on both
  branches of a binary is replaced by an affine function of that binary,
  and clique substitutions of binaries); slack removal (`removeSlacks`);
  dependent equations; parallel rows; the merge of parallel columns;
  sparsification and equality-row addition; coefficient strengthening
  (`strengthenInequalities`); rounding of integer bounds and of the sides
  of all-integer rows; implied integrality from an equation; probing
  and enumeration. (Lifting for probing is off by default,
  `mip_lifting_for_probing=-1`, and is not covered: a lifted row is
  equivalent to the original one only together with the clique table.)
  A probing substitution of a dual column writes the binary into the dual
  rows, and a parallel-row merge can make an equation of two inequalities
  over both blocks; neither removes a point, and the argument below does
  not need equations to stay within one block.
* **Lock-based fixing of an untransformed primal column (P)**: the
  lock-based part of `dualFixing` at a finite bound, and `emptyCol`, for a
  column of the current model that presolve has not transformed
  (`origColTransformed`: shifted, scaled or a merge of parallel columns) and
  whose original column is primal (below `orig_first_dual_col`). Its
  current value is the value of that one original primal column, so the
  fixing is a constraint on a primal column, whatever presolve has
  substituted in terms of it; the lock-free move keeps every row of the
  current model satisfied without raising the objective, so the reduced
  model keeps an optimal point.
* **Existence-based on primal columns only (P)**: every other HPresolve
  reduction (dominated and weakly dominated columns, dual fixing with
  substitution or bound strengthening, stuffing, parallel-column dominance,
  implied equations, dual-implied bound tightening, dual detection of
  implied integers) at an application whose restriction, in original
  columns, involves primal columns only. Safe by Lemma 1 whatever the
  argument. Whether a given application is of this kind depends on the
  reductions before it (substitutions can bring columns of both blocks into
  one row); it is not decided per rule here. On models with capacity links
  the guard below switches all of these rules off, the (P) applications
  included.
* **Not shown safe**: the same existence-based rules at an application
  whose restriction involves a dual-block column (`lambda`, `mu`, `u`): a
  dominated or forcing dual column, an implied equation of a row that
  contains a dual column (the McCormick rows, the SD row, a cut row at a
  restart), free-column substitution through such an inequality, dependent
  free columns, the dual detection of an implied integer on a dual column,
  the dominance cases of parallel dual columns; and the lock-based or
  empty-column fixing of a dual-block or transformed column. Such a
  restriction may cut into `Q(p)`; whether some point of `Q(p)` always
  survives it is open. An implied equation of a McCormick row would be
  harmful: written as `u_v = h_v - m_v y_v` it forces `h_v >= m_v` at
  `y_v = 1`, against a capacity cut with `m < m_v`. Whether HPresolve can
  derive that equation on this model was not decided; the fuzzing below
  never produced a wrong optimum.
* **Symmetry handling: not shown safe.** Detection runs on the cut-free
  presolved model (at the root and after every restart), and the generators
  are automorphisms of that model. HiGHS fixes, in every orbit of the node's
  stabilizer, all binaries once one of them is fixed in the local domain,
  whether by branching or by propagation (`StabilizerOrbits::orbitalFixing`),
  and propagates orbitopes. These keep an optimum by an argument over the
  whole tree that HiGHS does not state; they are not single restrictions
  that keep an optimal point of the model they act on, so Lemma 1 does not
  cover them. What holds: the generators map binaries to binaries and keep
  the objective, so the set of optimal binary parts is invariant under
  them, and by Lemma 2 no other restriction of a round removes an optimal
  binary part. A proof would need HiGHS's symmetry argument restated on the
  projection to the binaries; that is not done here. The generators need
  not map the cut of one link to the cut of another (`cap_v` depends on
  `(w_v, outdeg_v, M_v, Z, Lambda)`, and nothing forces a generator to
  respect it).

### The capacity-cut guard

Where capacity links are published, the guard (`HPresolve::capacityGuard`
and a gate in `HighsMipSolverData::runSetup`; always on, there is no
option) switches off every reduction of the "not shown safe" items and
symmetry detection, on the main MIP. At the default
`mip_lifting_for_probing=-1`, what remains is (V) and the lock-based (P),
so the Theorem applies; lifting for probing, if a user switches it on, is
not covered (see "Status for the paper"). In the code:

* the fork's dual-reduction ban (`HPresolve::dualReductionsBanned`, the
  sites the complementarity ban uses): `detectDominatedCol` (dominated,
  weakly dominated and forcing columns), `dominatedColumns`, the implied
  equations in `rowPresolve`, the implied-equation sides in
  `checkUpdateColImpliedBounds`, `isImpliedIntegral` and `isImpliedInteger`,
  free-column substitution through an inequality (`singletonCol`,
  `aggregator`), `removeDependentFreeCols`, `singletonColStuffing`, and
  `dualFixing` beyond its lock-based part (via `complDualFixExempt`, so
  `bilevel_presolve_compl_dual_fixing=off` also stops the lock-based part);
* additionally: the dominance cases of `detectParallelRowsAndCols` (the
  merge stays), the dual detection of `isImpliedInteger`, and the lock-based
  and empty-column fixing of every column but an untransformed primal one
  (`capacityGuardKeepsCol`, which reads the block boundary
  `orig_first_dual_col` that `publish_capbound_links` publishes);
* in a restart presolve, the parallel-row reduction whose surviving row
  would be a cut row (`detectParallelRowsAndCols` skips a cut-row
  candidate), so that a cut row never absorbs a model row and never becomes
  an equation (see (A4));
* symmetry detection (`HighsMipSolverData::runSetup`);
* the C5 redundant-pair release (`HPresolve::complRedundancyRelease`,
  option `bilevel_presolve_compl_redundancy`), since issue #417: it is an
  existence-based reduction on a dual-block column, the kind the "not shown
  safe" list collects, and it acts since the pairs are registered next to
  the rows (see "The pair features next to the capacity cut (#417)").

The guard is coarser than the open items: it also switches off
applications of class (P), which are proven safe, because the ban sites do
not distinguish primal from dual columns. The parallel-row item is not a
reduction of the "not shown safe" list; it serves (A4).

Why these and not more: the "not shown safe" items are the reductions the
proof does not cover. One of them is a concrete risk direction, the implied
equation of a McCormick row (see above); whether HPresolve can derive it on
this model is not decided. Models without published capacity links (every
plain MIP, every pair model, an exact-SD model with
`bilevel_sd_capacity_bounds=off`) are not affected: `capacityGuard` and the
symmetry gate test `orig_model_->bilevel_.sd_capbound.links`, which only
`publish_capbound_links` fills.

**Sub-MIPs.** The guard is off in sub-MIPs (`mipsolver->submip`), which
receive the links with their model (the remap runs there) but refuse the
separator. This is sound because nothing a sub-MIP decides reaches the main
search except its solution: `solveSubMip` passes the sub-MIP's solution to
`trySolution` on the main model, so it enters only as an incumbent, a point
of `M` (C1); the clique table and the implications are copied into the
sub-MIP (`clqtableinit`, `implicinit`) and not written back; the pseudocost
initialisation is read only; the sub-MIP's return value only steers the
fixing rate of the next sub-MIP. No other export path was found in
`HighsPrimalHeuristics.cpp`.

### Cost of the guard (2026-11-30, a 48-core machine)

Panel, two binaries built the same day, each copied with its libraries into
its own directory and run with `LD_LIBRARY_PATH` on it: "off" is
`origin/develop` at `1f15caf9b6` (no guard), "on" is this branch at
`86ad98f445` (the guard at that commit; see below for the later
parallel-row item).
Instances: 9 gated networks (the vendored `tree-25_1-3-3_001` and
`rndgraph-25_1-3-3_002`, and the seven curated-espresso instances where the
capacity path publishes links). Runs: `-r lp-lp` and `-r mip-lp`
(`BEERS_ALLOW_MIP_LP=1`), `-o random_seed=` 0-5, `-t 300 -j 1 -V`, the
strategy-value cuts on (their default in those binaries),
`BEERS_SD_CAPBOUND_DEBUG=1`, each under `timeout 400`; 216 runs, logs of
run `issue182b-scratch/panel2` on that machine. Six runs at a time, each
pinned with `taskset` to one of the CPUs 0, 3, 6, 9, 12, 18, with the off
and on runs of one cell started next to each other. AGENTS.md allows at
most three concurrent jobs for timing comparisons, so the times are coarse;
node counts and solved status are the evidence. Nodes and time are shifted
geometric means over the six seeds (shift 10 nodes, 1 s, the shift
subtracted again); "generators" is the number HiGHS's symmetry detection
reports in the off arm at seed 0 (in the on arm detection does not run, and
no on-arm log reports generators).

| instance | mode | solved off/on | obj agree | nodes sgm off/on | time sgm off/on (s) | generators (off, seed 0) |
|---|---|---|---|---|---|---|
| rndgraph-25_1-3-3_002 | lp-lp | 6/6 , 6/6 | yes | 10 / 11 | 0.40 / 0.50 | 6 |
| rndgraph-25_1-3-3_002 | mip-lp | 6/6 , 6/6 | yes | 10 / 11 | 0.32 / 0.43 | 6 |
| rndgraph-50_1-3-3_002 | lp-lp | 6/6 , 6/6 | yes | 266 / 371 | 3.25 / 3.56 | 1 |
| rndgraph-50_1-3-3_002 | mip-lp | 6/6 , 6/6 | yes | 367 / 444 | 3.54 / 3.70 | 1 |
| rndgraph-50_1-3-3_007 | lp-lp | 6/6 , 6/6 | yes | 723 / 681 | 4.89 / 4.23 | 4 |
| rndgraph-50_1-3-3_007 | mip-lp | 6/6 , 6/6 | yes | 723 / 681 | 4.62 / 3.98 | 4 |
| rndgraph-50_1-3-3_012 | lp-lp | 6/6 , 6/6 | yes | 284 / 344 | 4.62 / 4.71 | 2 |
| rndgraph-50_1-3-3_012 | mip-lp | 6/6 , 6/6 | yes | 568 / 547 | 5.38 / 5.23 | 2 |
| rndgraph-80_1-3-3_007 | lp-lp | 6/6 , 6/6 | yes | 814 / 812 | 16.67 / 15.59 | 0 |
| rndgraph-80_1-3-3_007 | mip-lp | 6/6 , 6/6 | yes | 754 / 754 | 14.25 / 14.60 | 0 |
| rndgraph-80_3-3-3_002 | lp-lp | 6/6 , 6/6 | yes | 1368 / 1372 | 26.96 / 27.44 | 0 |
| rndgraph-80_3-3-3_002 | mip-lp | 6/6 , 6/6 | yes | 1589 / 1591 | 30.39 / 30.46 | 0 |
| tree-25_1-3-3_001 | lp-lp | 6/6 , 6/6 | yes | 49 / 70 | 0.51 / 0.49 | 5 |
| tree-25_1-3-3_001 | mip-lp | 6/6 , 6/6 | yes | 52 / 70 | 0.45 / 0.42 | 5 |
| tree-50_1-5-5_007 | lp-lp | 6/6 , 6/6 | yes | 227 / 236 | 2.10 / 2.11 | 6 |
| tree-50_1-5-5_007 | mip-lp | 6/6 , 6/6 | yes | 251 / 230 | 1.80 / 1.78 | 6 |
| tree-80_2-2-2_002 | lp-lp | 6/6 , 6/6 | yes | 6 / 5 | 4.03 / 3.87 | 8 |
| tree-80_2-2-2_002 | mip-lp | 6/6 , 6/6 | yes | 6 / 5 | 3.84 / 3.64 | 8 |

Every one of the 216 runs ends Optimal, and within each instance all runs
of both arms report the same objective. Over all 108 cells per arm the
shifted geometric mean is 191.6 nodes off and 204.0 on (ratio 1.065), and
4.05 s off and 4.02 s on (ratio 0.992). The largest per-instance change is
`rndgraph-50_1-3-3_002` under `lp-lp`, 266 to 371 nodes. All runs take at
most about 30 s. Restarts are exercised: 32 on-arm runs (on five of the
nine instances) and 28 off-arm runs restart at least once
(`[root-timing] restart=1`).

A later commit added the parallel-row item of the guard. Rerun at seed 0 on
all 18 instance-mode cells with that binary, every cell has the same node
count and LP iteration count as the panel's on arm, so the panel stands
for the guard as shipped.

What the guard switches off on these instances, from the seed-0 `lp-lp`
logs (there is no cheap per-rule counter for the MIP presolve:
`presolve_rule_logging` reports only on LP presolve): symmetry detection
finds generators on 7 of the 9 instances in the off arm (1 to 8; none on
the two `rndgraph-80` instances); the presolved model of the on arm is
larger on 6 of the 9 instances, by 2 to 6 rows and 4 to 12 columns (for
example `tree-25_1-3-3_001`, 149 rows / 213 cols off, 152 / 219 on; with
the strategy-value cuts off, the default, 128 / 213 and 131 / 219), and
identical on `rndgraph-80_1-3-3_007`, `rndgraph-80_3-3-3_002` and
`tree-50_1-5-5_007`. So the switched-off reductions fire on these
instances; the panel does not show whether any of them would have removed
every representative optimum.

## The rows next to the pairs (2026-12-10)

Since the single builder, a model with the exact rows also registers its
complementarity pairs, and the pair machinery runs on it. The sections
above were written for the model without pairs. What carries over, and
what does not:

**The pairs remove no point of `M` at a binary `y` (proven).** By (C1)
every point of `M` at a binary `y` is an optimal primal-dual pair of the
follower LP, and an optimal primal-dual pair is complementary. So the pair
conditions hold at every such point; in particular every `Q(p)` is
unchanged, and (C2) and (C3) hold as stated. (C1) does not use the
zero-sum certificate; that certificate is needed for the capacity path's
objective conversion, as before, and for implied binarity.

**Restrictions derived from pairs.** A restriction that is valid for every
point of the system it reads *and that satisfies the pair conditions* is,
by the statement above, valid for every point of `M` at a binary `y`:
kind (V) for presolve, "valid for every point" on the tree side. Which
pair features are of this kind, which are cutoff-based and which are
existence-based is settled feature by feature in "The pair features next
to the capacity cut (#417)" below, from the code paths.

**Presolve.** With pairs registered, the fork's ban of dual reductions
under complementarity is on at the sites the guard also uses, and symmetry
detection reported no generators on the pair model with the guard off
(`tree-25_1-3-3_001`, `bilevel_sd_capacity_bounds=off`; it found 11 on the
pair-free model). The guard still adds its own
items (the dominance cases of the parallel-row and parallel-column
detection, the dual detection of implied integers, lock-based and
empty-column fixing outside the untransformed primal columns, the cut-row
candidate in a restart presolve). On `tree-25_1-3-3_001` the presolved
model is the same with and without the guard (152 rows, 222 columns).

**(A4) and the complementarity-row pins.** (A4) noted that, besides the
sites it lists, only the complementarity-row pins give a one-sided row a
second side, and that they need pairs. They act now. A pair is registered
on a lower-level row or on a follower bound, never on a cut row, so a cut
row still never becomes an equation; a pinned model row is a model row,
and using it as a pivot is of class (V).

**(A6), since issue #417.** Until #417, (A6) assumed that every pair
feature keeps its documented contract. The audit below replaces that
assumption by a classification of each feature from its code path. The
assumption does not vanish: it moves into (A5), which now also states that
the table below is complete.

## The pair features next to the capacity cut (#417)

Written 2026-12-12 for issue #417. Since 2026-12-10 the complementarity
pairs are registered next to the exact rows, so every pair feature runs on
the model that carries the capacity cuts. The owner's rule (2026-12-11):
a reduction that cannot be shown to keep an optimum that the capacity cut
also keeps is switched off on models with capacity links, unless that
guarantee is proven.

**Three classes.** Each feature below removes points of the current model
for one of three reasons.

* *Valid for every point of the system it reads* (rows, bounds, the
  domain, pools, the pair conditions). Such a restriction composes with the
  cut: the points of `W` satisfy that system (Lemma 2; in presolve, class
  (V) of Lemma 1), and they satisfy the pair conditions by "The pairs
  remove no point of `M` at a binary `y`". When the system read contains
  cutoff-based bounds, the restriction inherits the next class.
* *Cutoff-based*: it removes only points whose objective is not below the
  pruning limit. It composes with the cut while the limit is above the
  optimum, because every point of `W` has the optimal objective (C1).
* *Existence-based*: it keeps only some feasible or optimal point (a
  dominance, a dual shift, a map of every feasible point to another one).
  Two existence arguments do not compose by themselves. Such a feature is
  either proven to keep a point of some `Q(p)` or switched off by the guard.

**The inventory.** File references are to functions; the front-end rules
are those of `ll_presolve_spec.md`.

| feature | where | removes | class | verdict next to the cut |
|---|---|---|---|---|
| C1.a duality fixing, C1.b dead rows and bound releases, elastic chain (C1.c), C1.e empty-D pins | `LLPresolve` (front end) | follower bounds pinned, duals pinned to 0, rows flipped to `=` | universal or downward on the dual (see "Four kinds of restriction"); C1.e removes only duals | **proven** (#182: part of the definition of `M`; the composition lemma; single-rule certificates (A3)) |
| upper-level presolve: interval bound tightening on the leader rows, rounded for integer leader columns | `ULPresolve::fbbt_leader_boxes` (front end, `bilevel_presolve_upper_level`) | leader values that no point satisfying the leader rows takes | valid for every leader-feasible point; follower boxes are read, never written | **proven**: it acts before `M` is built and removes no bilevel-feasible point, so every `Q(p)` is unchanged (the dominated-column fixing that used to live here is now the lock-based fixing in HPresolve, row below) |
| C1.d dominated bounds, closed form `M_r`, reachability bound `M_v` | `LLPresolve::apply_dominated`, `lambda_bound_derivation.h`, `gated_network_structure.h` | dual values above the bound | existence-based (representative dual) | **proven** (#182: upward shift, downward operator and seed; "The combinations the code builds") |
| complementarity bound tightening: C2 scratch FBBT, C3 member upper bounds, the free-dual pass, the pair rules `col-dual-zero`, `col-slack-zero`, `col-slack-pos`, `col-dual-pos`, `row-dual-zero`, `row-nonbinding`, `row-pin-active` | `HPresolve::complementarityBoundTighten`, `complFreeDualUbPass` | dual values above an interval bound; the side of a pair whose partner is provably positive; a row pinned active | valid for every point of the system read (interval arithmetic on rows and hard bounds, then the pair condition) | **proven** (class (V)) |
| C6 infeasibility prescan | `HPresolve::complInfeasiblePrescan` | the whole model, when both sides of a pair are provably positive | valid for every point (read-only) | **proven** (class (V)) |
| release of resolved pairs and pair drop | `HPresolve::releaseResolvedComplementarityPairs`, `dropResolvedComplementarityPairs` | the partner side of a decided pair; a pair that holds for every value | valid for every point; the drop removes no point | **proven** (class (V)); the drop of a removed row with a possibly positive residual would relax the model and is logged as an error (never seen on the 434 curated instances); it is a defect detector, not a reduction |
| complementarity probing in presolve | `HPresolve::complementarityProbing` | the union of the bounds of both sides of a pair; a refuted side | valid for every point (reads no objective) | **proven** (class (V)) |
| **C5 redundant-pair release** | `HPresolve::complRedundancyRelease` (`bilevel_presolve_compl_redundancy`) | the released dual above 0 | existence-based | **guarded** since #417: off on models with capacity links (see below) |
| lock-based fixing of a non-member column outside the pair rows | `HPresolve::dualFixing` via `complDualFixExempt` (`bilevel_presolve_compl_dual_fixing`) | the column away from its lock-free bound | existence-based | **proven** where the guard lets it run: only untransformed primal columns (`capacityGuardKeepsCol`), class (P); on every other column it is off |
| stock dual reductions once the last pair is released | `HPresolve::dualReductionsBanned` | dominated columns, dual fixing and the other existence-based HiGHS rules | existence-based | **guarded**: `dualReductionsBanned()` stays true under the capacity guard when no pair is left, so the mechanism of issue #367 (stale implied row-dual bounds once the last pair is gone, fixed by #380) cannot run on this class either |
| complementarity propagation (member pins, row pins, nonbinding rows) | `HighsDomain` members in `beers/mip/DomainMembers.cpp` (`bilevel_compl_propagation`) | pair sides, row slack | valid for every point of the domain read | **proven** (Lemma 2) |
| lambda probe pins | `beers/mip/LambdaProbe.cpp` (`bilevel_lambda_probing`) | a pinned primal side in the local domain | valid for every point of the local domain (which may hold cutoff-based bounds) | **proven** (Lemma 2) |
| root complementarity probe and its decisions, pair-restart check decisions | `beers/mip/MipSolverDataProbe.cpp`, `HighsMipSolverData::incumbentCutoffDecides` (`bilevel_root_probing`, `bilevel_mixed_pair_restarts`) | refuted sides, the whole tree when no improving point exists | cutoff-based ("no solution below the limit") | **proven** while the limit is above the optimum |
| root reduced-cost caps inside the probe pass: `x <= max(value, lower) + (cutoff - root LP value) / d` on pair members, then propagation | `HighsMipSolverData::applyRootRedcostCaps` | member values above the cap, in the probe's domain (the decisions it leads to reach the global domain) | cutoff-based (reduced-cost fixing against the root LP under the cutoff) | **proven** |
| FBBT of harvested probe dual proofs on the global domain | `HighsMipSolverData::applyProbeProofFBBT` | column values that violate a dual proof `sum vals x <= rhs` of a refuted probe LP (Farkas or objective-bound exit, globalized against the pristine domain) | cutoff-based: each proof holds for every point of the global domain with objective below the cutoff, and the step is single-row interval arithmetic on it | **proven** |
| improving-solution lower bound of the root probe: the maximum over probed pairs of `min(zA, zB)`, recorded only below the cutoff and folded into the global lower bound | `beers::mip::ComplProbeState::updateImprovingLb`, `updateLowerBound` | no column value; it raises the global dual bound, which ends the search earlier | cutoff-based: an improving point takes one side of each pair, so its objective is at least the LP bound of that side; the points of `W` have the optimal objective, so the bound does not exceed it while the limit is above the optimum | **proven** |
| global bounds from the open nodes: a column bound becomes the loosest bound of that side over all open nodes | `HighsNodeQueue` (`beers/mip/NodeQueueMembers.cpp`) | values that no open node admits | valid for every point that lies in an open node | **proven**: by Lemma 2 a point of `W` lies in an open node while the limit is above the optimum, so it satisfies the deduced bounds |
| reduced-cost tightening on pair columns (root replay, node) | `beers/mip/MipSolverDataProbe.cpp` (`bilevel_reduced_cost_tightening`) | member upper bounds | cutoff-based | **proven** |
| dual clean-up | `beers/mip/LambdaCleanup.cpp` (`bilevel_dual_cleanup`) | a subtree, when the stationarity system has no dual point in the local domain; otherwise it only changes which dual the branching rule scores | valid for every point of the local domain (which may hold cutoff-based bounds) | **proven** (Lemma 2). This corrects the earlier statement that the clean-up imposes nothing |
| branching-point prune at a gap of zero | `beers/mip/ComplementarityBranching.cpp` | a node whose bound reaches the limit | cutoff-based | **proven** |
| pair branching | `ComplementarityBranching.cpp` | nothing (a partition) | — | **proven** |
| complementarity (intersection) cuts at the root and in the tree, node-cut globalization, bound-product cuts | `beers/mip/ComplementarityCuts.cpp` (`bilevel_compl_root_cuts`, `bilevel_compl_node_cuts`, `bilevel_node_cut_globalization`, `bilevel_bound_product_cuts`) | points that violate a pair within the domain read | valid for every point of that domain; "optimality-valid" in [intersection_cuts.md](intersection_cuts.md) means they inherit the cutoff-based bounds of the global domain | **proven** (Lemma 2) |
| conflicts | `HighsDomain` conflict analysis returns early on pair models; dual-proof conflicts of the node relaxation | — / points above the limit | cutoff-based | **proven** |
| pair restarts | `HighsMipSolverData::performRestart` | the global domain becomes model bounds; HPresolve runs again | the classes of the reductions that run | **proven** for what runs: the guard holds in every restart presolve of the main MIP, so C5 and the other guarded rules stay off there too, and no C5 release exists whose implications a restart could carry over |
| primal heuristics (CLNS, complementarity RINS, PADM, greedy, the guessed-cutoff sub-MIP) | `beers/mip/RootPrimal.cpp`, `HighsPrimalHeuristics` | nothing beyond submitted solutions (sub-MIPs keep their reductions private) | — | **proven** (as in "Sub-MIPs") |
| parallel tree at `-j >= 2` (asynchronous loop and barrier loop): merge of worker global-domain changes, cut and conflict pools, limits, node transfer | `TreeSearchDriver::syncGlobalDomain` and the channels of "The parallel tree next to the capacity cut (#434)" | each change comes from one of the features above in a worker | inherits; the argument is universal in `W`, so facts of different workers merge | **proven** (#434) |

**C5: no composition argument.** C5 fixes a pair's dual `lambda` to 0 when
a certificate shows a map `T` of every feasible point of the current
model to a feasible point with `lambda = 0`: `T` lowers `lambda` to 0,
shifts one free cost-0 non-member helper column `z` by `-t lambda`, and
moves one cost-0 non-member column-singleton absorber per equality row of
`lambda`. Lemma 1 would need, for every `p` in `Opt` with a point of the
reduced model above it, a point of `Q(p)` that satisfies `lambda = 0`.
The natural candidate is `T(q)` for a point `q` of `Q(p)`. It keeps the
objective and every `h_v` of a link (each is a pair member, so it is moved
only when it is the released `lambda`, and then lowered to 0). But it does
not keep the primal part: nothing in the certificate checks the block of
the helper and the absorbers. On the KKT model as built they are
dual-block columns (the rows of `lambda` are stationarity rows and rows of
the strong-duality block, and a primal follower column sits in pair rows,
which the certificate refuses), but presolve substitutions can bring
columns of both blocks into one row (see "Which HiGHS presolve reductions
are safe"), and a column that presolve eliminated earlier is
reconstructed from the moved columns by the postsolve stack, whatever
block it belongs to. So `T(q)` can lie above another optimal primal part
`p'`, and then nothing gives a point of `Q(p)` with `lambda = 0`:
property (E) can fail for `p`. (E) is what lets a later class
(P) restriction (the lock-based fixing that the guard keeps) choose its
optimum freely; without it, a C5 release followed by such a fixing can, as
far as the proof goes, keep only optima without a representative dual.
Restricting C5 to dual-block helpers and absorbers with no eliminated
column depending on them might close this gap; that was not worked out,
it would be a second form of the rule for one class, and C5 released no
pair on the 72 benchmark instances of this class and one pair on 2400
small networks (below). Following the owner's rule,
C5 is switched off on models with capacity links instead. With C5 off,
the question of the implications a restart carries over from a C5 release
does not arise.

**Measured cost of the C5 guard.** See "Cost of the C5 guard (2026-12-12)"
below.

**What remains assumed.** (A1) exact arithmetic: the C2 scratch bounds
carry no outward margin (a documented gap of order `1e-13`,
`ll_presolve_spec.md`), and the C5 certificate, now off on this class,
evaluated its direction conditions in floating point. The list above was
assembled by reading the code paths that write bounds, cuts or prunes for
pair models; its completeness is part of (A5). The parallel tree's merge of
worker domain changes, assumed here until #434, is proven in "The parallel
tree next to the capacity cut (#434)".

### Evidence for the pair form (2026-12-10)

All 72 instances of BOBILib network-interdiction/inter-fire
(36 `tree-*`, 36 `rndgraph-*`), `-r lp-lp` and `-r mip-lp`, one thread:
every run ends Optimal with the objective of the pair-free form, in every
form measured on 2026-12-10 (the numbers are in the `bilevel_sd_exact_row`
row of [solver_options.md](solver_options.md)). Against brute force: 700
small gated networks in both relaxations (591 with implied binarity and
the reachability bound, all with capacity links), 300 more with every
heuristic off, 24 runs at `-j 2`: every optimum equal.

The cut is live: ctest `beers_synth_sdjoint_capcuts` requires separated
capacity cuts, and the mutation control `beers_synth_sdjoint_capmut0.1`
(the capacity bound scaled to a tenth) returns the wrong optimum 1. That
control bites only at a factor of 0.2 or below on its instance: a too
small bound shows only when the cut removes the optimum before an
incumbent holds it. On the panel the factor 0.5 gave a wrong optimum on 23
of 164 fired instances with the heuristics on and on 10 of 164 with them
off, so the heuristics do not mask the cut and the panel, not the single
control, is the instrument with power.

### Cost of the C5 guard (2026-12-12)

Two binaries built from the same tree on 2026-12-12, each copied with its
library into its own directory and run with `LD_LIBRARY_PATH` on it:
"base" is `feat/exact-sd-unified` at `68a27cb95f` (no C5 guard), "guard"
is this branch (C5 off under the capacity guard). Instances: all 72 of
BOBILib network-interdiction/inter-fire (36 `tree-*`, 36 `rndgraph-*`),
`-r lp-lp` and `-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`), `-t 300 -j 1 -V`,
`BEERS_PRESOLVE_TIMING=1`, the two arms of one cell side by side on two
pinned CPUs, one further single-thread job on the machine.

| mode | solved guard / base | objectives equal | node counts equal | total time guard / base | shifted geometric mean (1 s) |
|---|---|---|---|---|---|
| `lp-lp` | 72 / 72 | 72 of 72 | 72 of 72 | 378.7 s / 378.1 s | 2.269 s / 2.270 s |
| `mip-lp` | 72 / 72 | 72 of 72 | 72 of 72 | 325.2 s / 325.8 s | 2.022 s / 2.030 s |

Every instance publishes capacity links. In the base arm C5 is called in
the main presolve (7 calls per run) and releases no pair on any of the 144
runs, also not in the 22 runs per mode that restart; in the guard arm it
is not called in the main presolve. The trees are identical, so the guard
costs nothing measurable on this class; the time differences are noise.
(C5 is still called in sub-MIPs, where the guard is off by design.)

**Brute force.** The generator of the PR #370 panel (`gen2.py`: tiny
gated networks, every binary leader point enumerated) was extended by a
decoupled follower side block (`gen7.py`: rows with right-hand side 0 and
no leader entry over fixed, free and boxed cost-0 columns, some of them
tight at every point, an idle budget column fixed at 0, a gate with upper
bound 0), so that C5 has columns to release next to the capacity links.
1200 instances (seeds 0-1199), both relaxations, `-t 30 -j 1`, with the
base binary (C5 unguarded): 2400 runs, 1422 of them with capacity links;
C5 released a pair in 396 runs, in one of them next to capacity links
(seed 448 under `mip-lp`, in its restart presolve; vendored as
`synth_sd_capguard_c5`). No run returned a wrong optimum; 4 runs on
instances without links reached the time limit. Most instances whose side
block gives C5 something to release fail the gated-network fingerprint,
so the panel exercises C5 next to the cut only once. Finding no wrong
optimum is not a proof that the unguarded C5 is safe; the guard does not
rest on this panel.

## The parallel tree next to the capacity cut (#434)

Written 2026-12-13 for PR #434. At `-j >= 2` the tree search runs several
workers (`beers/mip/TreeSearchDriver.cpp`,
`beers/mip/AsyncTreeSearch.cpp`): the asynchronous loop on a model with
complementarity pairs, which since 2026-12-10 includes every model with
capacity links, and upstream's barrier loop on a model whose presolve (at
the root or at a restart) left no pair. Until this section the parallel
tree was an assumption of the proof: the tables above listed the merge of
the workers' domain changes as "assumed, not audited". This section proves
that the Theorem above holds for both loops, under the same assumptions
(A1)-(A5), and lists every channel through which workers exchange state.

### What the proof quantifies over

The question for a parallel search is whether facts that different workers
derive can be merged. If the argument chose one representative optimum per
derivation, worker A could keep representative `R1` and worker B
representative `R2`, and a fact of A could remove `R2` while a fact of B
removes `R1`. The argument above does not work that way. It fixes, for a
search round, the set `W` of tracked points: every point of every `Q(p)`,
`p` in `Opt`, that satisfies what is in force at the start of the round.
Lemma 2 shows that no restriction of the round removes ANY point of `W`
(while the limit is above the optimum): each tree-side restriction is
valid for every point of the system it reads, or cutoff-based, or a
capacity cut, which holds on every `Q(p)` by (C3). None of them selects a
representative. A choice between optima happens in one place only, the
class (P) restrictions of a presolve (Lemma 1), and there the choice is
absorbed by property (E), which again speaks of every `p` that still has a
point above it, not of a chosen one.

So the tree side is universal: each restriction preserves every point of
`W`, and a family of restrictions that each preserve every point of `W`
preserves every point of `W` together, in whatever order and from whatever
thread they come. Merging is sound as soon as four things hold, which the
rest of this section shows:

* **(P0)** the master domain, the master cut and conflict pools, the
  clique table, the implications and mipdata's limits are written only
  while every worker is parked or joined (at a pause, between barrier
  rounds, before the workers exist and after they are joined); the
  workers read them without a lock between pauses (node-cut
  globalization reads the master domain, `ComplementarityCuts.cpp:2358`;
  clique separation reads it, `HighsCliqueTable.cpp:1823`; a worker's
  domain propagates over the master pools registered with it; objective
  propagation reads mipdata's limit), and those reads are sound only
  because nothing writes these structures meanwhile. A main-thread write
  between pauses would break (P1) silently; the temporary node LPs without
  a worker were such a write (fixed, below);
* **(P1)** every fact a worker publishes (into its copy of the global
  domain, its cut pool, its conflict pool, the lock-free limits, its
  solution buffer) is of one of the kinds of Lemma 2 and was derived from
  inputs that every point of `W` satisfies;
* **(P2)** every presolve, and every other existence-based reduction, runs
  on the main thread with no worker running;
* **(P3)** every limit a worker prunes against is the objective of a point
  of `M` that the serial acceptance records (or beats) by the end of the
  search.

### (P2): existence-based reductions never run beside the workers

Workers run no presolve of the main MIP. The root presolve runs before any
worker exists. A restart is decided either at a pause of the asynchronous
loop (the workers are parked; a confirmed restart sets the stop flag before
they are released, so they leave their loops without another plunge, and
`tg.taskWait()` joins them before `performRestart`) or between two rounds of
the barrier loop (after the round's `taskWait`). The restart presolve and
`runSetup` therefore run on the main thread alone, and the capacity-cut
guard (`HPresolve::capacityGuard`, the symmetry gate in `runSetup`) acts
there exactly as at `-j 1`. The next driver's constructor destroys the old
workers (`destroyOldWorkers`) and builds new ones from the restarted model.
Symmetry detection being off, no worker holds orbits. A worker's sub-MIPs
(RENS, RINS, the guessed-cutoff sub-MIP on worker 0) run their own presolve
with the guard off, as at `-j 1`; they return only solutions ("Sub-MIPs"
above). The C5 release and the other guarded rules therefore never act on
the main model while workers run (inside a sub-MIP they act on the
sub-MIP's own model, which reaches the search only through its solutions),
and no existence-based tree-side restriction exists on this class (the
inventory of #417 lists none besides C5, which is off here).

### (P3): the limits of the workers

A worker prunes against the minimum of its own limit copy and the lock-free
limits `async_upper_limit_` / `async_optimality_limit_` (asynchronous loop;
`HighsSearch::getUpperLimit`, read once per node evaluation), or against its
own copy alone (barrier loop). A few steps read mipdata's limit instead
(objective propagation in `HighsDomain`, the complementarity reduced-cost
tightening); mipdata's limit is that of an accepted incumbent, written only
at syncs, so it is a value of the same kind and never below the worker's.
These values change in three ways.

1. `HighsMipWorker::lowerLimits` lowers the worker's copies, and in the
   asynchronous loop CAS-mins the lock-free limits, only for a point that
   passes `complementarityFeasible` on the presolved vector and
   `solutionFeasible` on the postsolved vector in the original space (the
   KKT model `M`). These are the two tests the serial acceptance
   (`HighsMipSolverData::addIncumbent`) applies first, with the same
   postsolve map; under (A1) a point that passes them is a point of `M`,
   so its objective is at least the optimum by (C1), and the serial
   acceptance takes it unless its upper bound is already at or below the
   point's objective. (The serial gate compares the point's objective in
   the presolved model with its upper bound before it transforms the
   point, while the worker sets its limit from the objective recomputed
   in the original space; the two values agree up to roundoff, which lies
   inside the feasibility tolerance that the Theorem already allows.) The point itself is buffered (`solutions_`) whenever
   it improves the worker's bound. With candidate one-opt, the moved point
   lowers the limits and the point as given is buffered; the serial
   acceptance rebuilds the same moved point from it (the step depends on the
   point and the model only, and its gate passes whenever the serial upper
   bound is above the moved objective), so again the serial upper bound
   ends at or below the value that set the limit.
2. The serial acceptance at a sync writes mipdata's limits and every worker
   copy, and `rebaseWorkerLimits` sets the lock-free limits from them.
3. A restart sets the lock-free limits to `+inf` and switches them off
   (`TreeSearchDriver::performRestart`) before the restart presolve; the
   next driver re-bases them.

The buffered solutions are synced at every pause and every barrier round,
after the asynchronous loop ends (also before a restart), and once more at
the end of `run`. Hence (P3): every limit value `L` that any thread uses is
`computeNewUpperLimit` of the objective `U` of a point of `M`, and the final
incumbent has objective at most `U`.

Timing follows from (P3). A cutoff-based fact that a worker derives under
`L` removes only points with objective at or above `L` (for the reduced-cost
and dual-proof steps: only points whose objective would exceed the limit).
If `L` is above the optimum, the points of `W`, which have the optimal
objective (C1), survive it, whatever another worker's limit is at that
moment; a later rise of a worker's copy (a rebase) does not invalidate
it, because the fact never depended on the limit staying low. If `L` is at
or below the optimum, the point that set it is within the tolerances of the
optimum and is recorded by the end of the search: the case "once the limit is at or below the optimum, the incumbent
is already within the tolerances" of the Theorem, with "already" replaced by
"by the end of the search".

### (P1): the channels

Each worker `i` owns a copy `G_i` of the global domain (`mipdata_->domains`),
a cut pool and a conflict pool attached to `G_i`, a pseudocost object, an LP
copy and its node relaxation, a live node queue and, in the asynchronous
loop, a public node queue. Worker 0 is the main thread; once the tree goes
parallel it works on its own copy too (`constructAdditionalWorkerData`), so
the master domain changes only at syncs. The table lists every channel
found, from a read of `TreeSearchDriver.cpp`, `HighsMipWorker.cpp`,
`HighsSearch.cpp`, `HighsSeparation.cpp`, `HighsLpRelaxation.cpp`,
`HighsDomain.cpp`, `HighsCliqueTable.cpp`, `HighsImplications.cpp`,
`HighsPrimalHeuristics.cpp`, `HighsCutPool.cpp`, `HighsConflictPool.cpp`,
`HighsNodeQueue.cpp` / `NodeQueueMembers.cpp`, `ComplementarityCuts.cpp`,
`SdCapBoundCuts.cpp`, `RootPrimal.cpp`, `MipSolverDataProbe.cpp` and the
node relaxation (`beers/node`). Line numbers are those of
`feat/exact-sd-unified` at `d6cbc768dd`.

| channel | where | what moves, in which column space | removes points? | verdict |
|---|---|---|---|---|
| worker global-domain changes up | `TreeSearchDriver::syncGlobalDomain` (`TreeSearchDriver.cpp:299`), at each pause and after each barrier round | the change stack of `G_i` (column bounds, and row bounds that complementarity propagation pushes as `isRow` entries), presolved space of the current model; only tightenings are applied to the master | yes | **proven**: `G_i` changes only by propagation of `G_i` (over its rows, the worker and master cut and conflict pools, cliques and implications; `pruneNode`, conflict analysis) and by the master's changes pushed down; by induction each entry holds at every point of `W` (Lemma 2), so their union does |
| master domain down | `resetGlobalDomain` / `doResetWorkerDomain` (`:323-370`) | the master's change stack replayed into every `G_i`, workers parked or joined | yes | **proven**: copies of facts that hold on `W` |
| cut pools | `syncPools` (`:287`), `HighsCutPool::syncCutPool` | worker cuts that entered an LP, added to the master pool with propagation and clique extraction on | yes | **proven**: every cut a worker pools is global by construction (the generic separators generate every cut from an aggregation with slacks that `HighsTransformedLp` substitutes through global bounds, `slackLower`/`slackUpper`; their reads of the LP's node-local row bounds only choose the aggregation, see the mod-k item below; complementarity and bound-product cuts are globalized against the master domain; conflict cuts from dual proofs are refused when the LP's row bounds differ from `G_i`'s, `rowBoundsLocallyModified`); capacity cuts hold on every `Q(p)` by (C3), see the next row. Propagation and clique extraction from a valid cut are valid for every point that satisfies it |
| capacity cuts in a worker | `SdCapBoundCuts::separateLpSolution` (`SdCapBoundCuts.cpp:100`) | rows `u - h + m y >= 0` over the remapped link columns, `m` from `Z` = the worker's `upper_bound` | yes | **proven**: the worker's `upper_bound` is set only by (P3) item 1 (a point of `M`) or by a rebase from mipdata (an accepted point), so `Z >= phi*` and (C3) holds; the per-worker caches (`last_Z_`, `emitted_M_`) only suppress emissions; links are remapped only at a restart, on the main thread |
| conflict pools | `syncPools`, `HighsConflictPool::syncConflictPool` | conflicts | yes | **proven**: conflict analysis returns early on pair models (`HighsDomain.cpp:3740`, `3768`, `3793`), so in the asynchronous loop the pools stay empty; in the barrier loop the model has no pairs, hence no row pins, and a conflict is valid for every point of the system read, or cutoff-based |
| clique table, implications | shared `mipdata_->cliquetable`, `mipdata_->implications` | read only under the parallel lock: clique merging, probing, `cleanupVarbounds` and clique extraction are skipped while the lock is on; the worker's clique-neighbourhood query count is deferred to the pause | no (in workers) | **proven**: written only on the main thread (root, pauses, restarts), from valid rows and cuts or under the cutoff (`extractObjCliques` in the serial acceptance), as at `-j 1` |
| incumbents, limits | `HighsMipWorker::addIncumbent`, `lowerLimits`, `publishAsyncLimits`, `syncSolutions`, `rebaseWorkerLimits` | solutions in presolved space, objective values | prunes (cutoff) | **proven**: (P3) |
| node queues | live queue, public queues (`drainLiveToPublic`, `takeNode`, steals), `performBounding` at a pause | open nodes: bound changes and branchings over the presolved columns, relative to the donor's `G_i`, with the donor's lower bound | bounding prunes (cutoff) | **proven**: see "Nodes moved between workers" below |
| global bounds from the open nodes | `HighsNodeQueue::pruneInfeasibleNodes` / `deduceGlobalBounds` (`TreeSearchDriver.cpp:1155`) | a bound every open node shares | yes | **proven**: called only in the barrier loop, after every worker's nodes are flushed into the global queue, so the frontier is complete; the asynchronous loop never calls it (its frontier is spread over the public queues), as `parallel_tree_search.md` requires |
| reduced-cost fixing | node: local domain (`HighsRedcostFixing`); root: `propagateRootRedcost` | local bounds; master bounds | yes | **proven**: the node step writes the worker's local domain only; the root step runs only in the serial acceptance and root separation on the main thread |
| complementarity propagation, row pins | `beers/mip/DomainMembers.cpp`, on `G_i` and local domains | pair sides, row bounds | yes | **proven**: valid for every point of the domain read (Lemma 2); row pins in `G_i` are global facts and move up like column bounds |
| lambda probe pins, dual clean-up, pair branching, node complementarity cuts | per-worker objects (`LambdaProbe.cpp`, `LambdaCleanup.cpp`, `ComplementarityBranching.cpp`) | local domain, subtree prunes | yes (subtree) | **proven**: local only, as at `-j 1`; no pin is stored globally |
| primal heuristics in a worker (randomized rounding, RENS, RINS, dives, the guessed-cutoff sub-MIP on worker 0) | `TreeSearchDriver::runHeuristics`, `HighsPrimalHeuristics`, `RootPrimal.cpp:103` | solutions to the worker's buffer; dual-proof conflict cuts of dives to the worker's cut pool | prunes via limits | **proven**: solutions under (P3); proof cuts against `G_i` under the worker's limit (cutoff-based); a sub-MIP copies the clique table, implications and pseudocosts in (`const`) and writes back none of them; the guessed cutoff stays inside its sub-MIP and only steers the next guess |
| node-heuristic hook (node PADM, user `kNode` heuristics) | deferred node points, replayed at the pause (`runDeferredNodeQueries`) | points to the serial acceptance | prunes via limits | **proven**: runs on the main thread with the lock off, as at `-j 1` |
| restart vote, incumbent and guessed-cutoff restart checks | worker 0's vote, the pause (`incumbentCutoffDecides`) | a restart decision; the check's probe decisions into the master domain | yes | **proven**: a restart decision removes no point by itself, and the restart runs as at `-j 1` (P2); the probe decisions are cutoff-based ("root complementarity probe" in the #417 table) and are applied on the main thread with the workers parked |
| statistics and steering state | pseudocosts (`syncGlobalPseudoCost`), node, leaf and LP counters, `pruned_treeweight` (under `stats_mx`), the cut-use and globalization phases, the branching-point decision (atomics, a mutex), the node-relaxation counters (`node_recoveries_` and its neighbours are `std::atomic`, `beers/mip/MipCounters.h`), the parallel capacity-cut counts of the `[async-tree]` line (atomics) | numbers | no | **proven**: they choose what to branch on, which heuristics to run and when to restart, never which points to remove; several counters are read without the lock (`checkLocalLimits`, the guessed-cutoff schedule), which affects only those choices |
| warm-start tag of a stolen node | `HighsSearch.cpp:854-855` (the node's `LpStartTag`), `BeersLpRoute.cpp:146-155` (`startSerial`) | the donor's start tags and a liveness holder into the donor's start store; the recipient matches a tag by payload kind and engine generation, not by store, so a foreign tag can select one of the recipient's own kept starts | no | **proven**: it chooses the starting basis of the node LP only; the LP is solved to its own status whatever the start (the holder is an atomic `shared_ptr` count, `BeersLpStartStore.cpp:153`) |
| dual bound | `updateLowerBound` at pauses and rounds: the minimum over the public queues, the global queue and the bounds of stacks abandoned at a limit; `unsolved_node_lb_` | the reported dual bound | ends the search at the gap tolerance | **proven**: a node's lower bound is valid for every point of `W` in it, and at a pause every worker is parked with its nodes drained into its public queue |
| a worker's global domain proven infeasible | `AsyncTreeSearch::plunge` sets `st.infeasible` | closes the whole tree | yes | **proven**: `G_i` holds only facts satisfied by `W`, so it is infeasible only when `W` is empty, i.e. when some limit is at or below the optimum, and then (P3) records the incumbent |
| parallel root probe (side threads, `bilevel_parallel_root_probe`) | `HighsMipSolverData::complementarityRootProbe` (its parallel branch, `MipSolverDataProbe.cpp`), each worker running a `ProbePass`, at the root and inside the serial acceptance | side decisions through a shared bus; proofs globalized against a pristine copy of the master domain at the pass's start, under the pass's cutoff | yes | **proven**: each decision refutes a side for every point of the probe domain, with the decisions it drained before, whose objective is below the cutoff; by induction over the bus order every point of `W` satisfies all of them, as in the serial pass |
| root LP race, PADM lanes, root analytic centre and symmetry tasks | `LpRelaxationRootRace.cpp`, `heuristic_manager.cpp`, `HighsMipSolverData.cpp:449-587` | one LP solution; candidate points through the serial acceptance; the analytic centre | analytic-centre fixing | **proven**: the same results as the serial computations of the table "Tree-side restrictions" (symmetry detection is off under the guard) |

One defect turned up on the way, and one suspected gap was checked;
neither is specific to the capacity cut.

* **Temporary node LPs without a worker (fixed in #434).** The fallback LP
  of an all-integer-fixed node (`HighsSearch::branch`) and the recovery LP
  (`recoverWithJointRelaxation`) were built without a worker. Under the
  parallel lock such an LP sent a point it found to the serial
  `addIncumbent` from a worker thread, which writes the master domain, the
  incumbent and the node queue while the other workers run (a data race on
  the master state, outside every argument above). Both LPs now carry the
  search's worker, like every other worker LP; the point goes to the
  worker's buffer. The routes are rare (the recovery LP serves node
  relaxations other than the default only).
* **Mod-k cuts from node-local row pins (issue #436): checked, not a
  gap.** The mod-k separator reads the LP's own row bounds, which carry
  the node-local pins of row-active branching, and for a row pair whose
  presolved row is one-sided at its lower side the pin would become the
  `<=` side of its mod-k system. That system only chooses the weights
  `w`. The cut itself is generated from the homogeneous aggregation
  `sum_i w_i (a_i x - s_i) = 0` with right-hand side 0
  (`HighsModkSeparator.cpp`, `foundCut`: `rhs = 0.0` before each
  `generateCut`), and `HighsTransformedLp` substitutes each slack `s_i`
  through its global bounds (`slackLower` / `slackUpper`) and each column
  through global bounds, so the cut holds at every point of the model's
  rows and global bounds whatever the pins are; a pin can only make mod-k
  try a combination whose cut then turns out not violated. A census with
  a temporary counter (`-j 1`, all 72 gated networks in both relaxations
  and 30 further interdiction instances in both, 15 of which get the exact
  rows under `-r mip-lp`; on these 159 runs with the exact rows 45 850
  mod-k system rows over 22 168 separation calls and 2 409 mod-k cuts)
  found no system row whose side differed from the global one: all
  160 locally modified rows had a raised lower bound on a `<=` row (an
  upper-side pin), whose `<=` side is the global one, and no lower-side
  pin occurred. So no mod-k cut was even built from a pinned side, and the
  argument above, not the census, is what rules out a leak.

### Separators and propagators on `sd_exact_rows` models (#436)

Every component below runs on a model with the exact rows, at `-j 1` and in
every worker. The question for each is whether a GLOBAL cut or fact can
depend on a node-local bound (a branching bound, a row pin pushed into the
LP by `flushDomain`, a local propagation result). Line numbers as above.

| component | where | node-local input | global output | why the output is global |
|---|---|---|---|---|
| tableau separator | `HighsTableauSeparator.cpp:199-235` | the node LP's basis and point | cut pool | aggregation of LP rows with slacks, `rhs = 0`, `generateCut` through `HighsTransformedLp` (global slack and column bounds) |
| path separator | `HighsPathSeparator.cpp:31-50, 205-363, 391-540` | LP row bounds (pins included) to classify rows as `=`, `<=`, `>=`; the LP point | cut pool | as the tableau separator; the classification only chooses the rows to aggregate |
| mod-k separator | `HighsModkSeparator.cpp:93-122` (system), `207-243` (`foundCut`) | LP row bounds to set up the GF(k) system that picks the weights | cut pool | the weights only choose the aggregation; the cut is generated with `rhs = 0.0` through `HighsTransformedLp` |
| cMIR, lifted knapsack and mixed covers | `HighsCutGeneration.cpp:217, 281, 505, 1053` | none (they act on the transformed row) | the cut of the calling separator | work on `HighsTransformedLp`'s row, which reads global bounds only; no LP row bound is read (searched) |
| implied-bound cuts | `HighsImplications.cpp:658` (`separateImpliedBounds`) | the LP point | cut pool | cached global implications and the worker's global domain; probing is skipped under the parallel lock |
| clique cuts | `HighsCliqueTable.cpp:1811` (`separateCliques`) | the LP point | cut pool | the global clique table; reads the master domain (premise (P0)) |
| complementarity (intersection) cuts | `ComplementarityCuts.cpp:2306-2330, 2473-2490` | at the root, the root LP (local = global); at nodes, the node LP | cut pool | root cuts only at the root evaluation (`root_eval_active_`), node cuts are off by default (`bilevel_compl_node_cuts`); when on, the node-local cut is never pooled and only its companion globalized against the master domain is (`poolGlobalCut`, `:660`) |
| bound-product cuts | `ComplementarityCuts.cpp:963` | node LP | cut pool | need node cuts (off by default); globalized against the master domain |
| capacity cuts | `SdCapBoundCuts.cpp:100-185` | none (no LP read beyond column counts) | cut pool | `Z` from the worker's incumbent bound, (C3) |
| SD root aggregate, strategy-value cuts | `SdRootAggregate.cpp`, root cuts of the bilevel layer | root only | model rows / cut pool | built at the root on the global domain |
| cut-pool separation | `HighsSeparation.cpp:337-342` | the LP point | LP rows (selection) | selects existing global cuts |
| domain propagation, complementarity propagation | `HighsDomain`, `DomainMembers.cpp` | local domains propagate locally | a worker's global domain | the global domain propagates only over global rows, pools and its own bounds |
| dual proofs, conflicts | `HighsLpRelaxation.cpp:977, 1092`; `HighsDomain.cpp:3740, 3767, 3793` | node LP | conflict cuts | refused when the LP's row bounds differ from the global domain's (`rowBoundsLocallyModified`); conflict analysis returns early on pair models |
| reduced-cost fixing, λ-probe, dual clean-up | `HighsRedcostFixing.cpp`, `LambdaProbe.cpp`, `LambdaCleanup.cpp` | node LP | local domain only | node steps write the local domain; root steps run on the main thread on the master domain |

No zero-half separator exists in this code base. No component turns a
node-local bound into a global cut or fact.

### Nodes moved between workers

A queued node is a list of bound changes and branchings, recorded by the
worker that created it against its copy `G_d`; installed by worker `r`, it
is applied to `G_r`. The region a node stands for is the set of points that
satisfy its changes and the global domain it is installed against. Both
`G_d` and `G_r` hold only facts that every point of `W` satisfies ((P1),
first row of the table), so a point of `W` in the donor's region is in the
recipient's region: moving a node can enlarge or shrink its region only by
points outside `W`. The node's lower bound comes from a relaxation whose
rows, cuts and bounds every point of `W` in the node satisfies, so it is at
most the optimal objective for such a point, and `performBounding` against
a limit above the optimum keeps the node. An open node leaves the queues
only by being installed, bounded or dropped at a limit (then the status is a
limit, not Optimal); at a pause every worker has drained its stack into its
public queue (`plunge`, `drainLiveToPublic`), so the open nodes of the tree
are exactly the nodes of the public queues.

### The parallel round

Write `F(t)` for everything in force at time `t`: the master domain, every
`G_i`, every cut and conflict pool, the clique table and the implications.
Order the events of the parallel search by time (each fact enters a pool or
a domain at one instant; a pause and a barrier round are a single
main-thread step with no worker running). The induction of Lemma 2 runs
over this order: an event of worker `i` reads a subset of `F(t)` (its `G_i`,
its pools, the master pools registered with `G_i`, the shared clique table
and implications) together with its node's local changes; by (P1) the facts
it adds to `F` hold at every point of `W`, and its node-local facts hold at
every point of `W` in that node. So no event removes a point of `W` from
the open nodes while every limit used is above the optimum, and a point of
`W` stays in an open node (installed in some worker's search, in a live or
public queue, or in the global queue). The two ways the asynchronous loop
ends naturally (every entered worker idle with every public queue empty; an
infeasible `G_i` or master domain) and the barrier loop's (an empty global
queue; an infeasible domain) then need some limit at or below the optimum,
and (P3) puts a point within the tolerances of the optimum into the final
incumbent. A restart ends the round as in the Theorem: the pause or the
barrier round has synced the domains, pools and solutions before it, the
facts a worker had not yet synced are lost (a weaker `B_{k+1}`, which the
Theorem allows), and the round after the restart starts from `B_{k+1}`
with the tracked set the Theorem constructs. The pre-phase of the
asynchronous loop (one worker, until the frontier gate opens) is the serial
round loop. Hence the Theorem, and with it the solver's usual guarantee,
holds at every thread count.

### Evidence (2026-12-13)

Evidence, not proof. Binary `feat/exact-sd-unified` at `d6cbc768dd`
(Release), copied with its library into its own directory and run with
`LD_LIBRARY_PATH` on it. All 72 instances of BOBILib
network-interdiction/inter-fire (36 `tree-*`, 36 `rndgraph-*`), `-r lp-lp`
and `-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`), `-t 300 -V`, `BEERS_VERBOSE=1`
(for the `[async-tree]` line). `-j 1` runs three at a time, each on one
CPU; `-j 4` runs one at a time on four CPUs, on a 48-core machine. The
run is `async-capbound-audit-20261213` in the evaluation records.

| arm | runs | asynchronous tree ran | capacity cuts separated | both | Optimal | objective equal to `-j 1` |
|---|---|---|---|---|---|---|
| `-j 1`, seed 0, all 72 | 144 | 0 | 70 | 0 | 144 | reference |
| `-j 4`, seed 0, all 72 | 144 | 36 | 70 | 32 | 144 | 144 |
| `-j 4`, seeds 1-4, 12 instances | 96 | 86 | 80 | 74 | 96 | 96 |
| `-j 4`, gate forced open, seed 0, all 72 | 144 | 88 | 70 | 64 | 144 | 144 |
| `-j 4`, gate forced open, seeds 1-3, 12 instances | 72 | 71 | 59 | 59 | 71 | 71 |

The twelve instances are the nine `rndgraph-*` with the largest `-j 1`
trees (1 400 to 6 200 nodes) and the three largest `tree-*` trees. Most
trees of this family are small: at `-j 4` the frontier gate (8 open nodes
per thread) opens on 18 of the 72 instances per relaxation, so the
default arm alone exercises the asynchronous tree on a quarter of the
family. The "gate forced open" arms use a test-only build that sets the
gate to 2 open nodes (an environment override of `async_min_open` in
`TreeSearchDriver::run`, not committed), so the workers start as soon as
the tree has two open nodes; the asynchronous tree then runs wherever the
root does not close the tree. The capacity-cut counts are the solving
report's `SD capacity bound` row (cuts separated over all workers).

Every one of the 599 runs that finished reports the `-j 1` optimum; no
run ends at a limit. One run of the 600 aborted: `tree-50_1-5-5_007`, `lp-lp`, seed 3
with the gate forced open, at the root, before the tree started (glibc
heap-corruption abort, issue #445); 60 reruns of the same command ran
clean. This is a crash at the root, not a wrong answer.

ctest `beers_sd_capbound_async_j2_rndgraph50_012_{lplp,miplp}` runs
`rndgraph-50_1-3-3_012` at `-j 2` in both relaxations against its optimum
69/7 and requires the capacity-cut guard and the `[async-tree] workers=2`
line with positive counts `capcuts-parallel` (capacity cuts added under
the parallel lock) and `capcuts-side-workers` (those added by a worker
other than worker 0, the main thread): a worker separated a capacity cut
with its own incumbent bound, the step of the row "capacity cuts in a
worker" (47 of 94 at seeds 0-4; each worker's separator emits every link
once at its first separation with an incumbent). The gate opens in the
deterministic serial pre-phase, so the asynchronous tree runs on every
run. The control `beers_sd_capbound_async_j2_rndgraph50_012_capoff`
(`bilevel_sd_capacity_bounds=off`) requires both counts to be 0 and the
guard line to be absent, so the counts are not vacuously positive.

## Status for the paper

For the shipped solver:

* **Proven, under the assumptions below:** every combination in the table
  of representative dual bounds (penalty characterisation, composition
  lemma, closed form as a downward operator, reachability as a seed that
  survives C1.d); the capacity cut's own steps (i)-(iv) on the
  gated-network class that `detect` accepts since #183; and the capacity
  cut composed with every presolve reduction of the classes (V) and (P)
  and every tree-side restriction of the kinds listed in "Tree-side
  restrictions" (Lemmas 1 and 2 and the Theorem), in both orders at a
  restart and including the cut rows that a restart presolve transformed:
  while the pruning limit is above the optimum, a point of some `Q(p)`
  stays in an open node, so the solver ends with an incumbent within the
  MIP gap tolerances (`mip_rel_gap`, `mip_abs_gap`) and the feasibility
  tolerance of the bilevel optimum, its usual guarantee. On a model with
  published capacity links, at the default `mip_lifting_for_probing=-1`,
  the capacity-cut guard leaves only presolve reductions of these classes
  and switches symmetry handling off on the main MIP; sub-MIPs act on the
  main search only through their solutions.
* **Proven under (A5), pair features (#417):** with the pairs registered next to the
  rows, every pair feature that runs on this class is valid for every
  point of the system it reads, cutoff-based, or one of the representative
  dual bounds of #182; per feature in the table of "The pair features next
  to the capacity cut (#417)": the front-end rules C1.a-C1.e, C1.d, the
  closed form and the reachability bound; the complementarity bound
  tightening (C2, C3, the free-dual pass, the pair rules and row pins), the
  prescan C6, the release and drop of resolved pairs and complementarity
  probing in presolve; the lock-based fixing of untransformed primal
  columns outside the pair rows; complementarity propagation, lambda probe
  pins, the root probe and the pair-restart decisions, reduced-cost
  tightening on pairs, the dual clean-up's prune, the branching-point
  prune, pair branching, complementarity and bound-product cuts and their
  globalization, conflicts, pair restarts and the primal heuristics; the
  probe's reduced-cost caps, proof FBBT and improving-solution lower bound,
  the global bounds from the open nodes and the upper-level presolve. This
  is conditional on (A5): the table must list every feature that removes
  points on this class.
* **Switched off, not proven:** on this class, the existence-based HiGHS
  presolve reductions at applications whose restriction involves a
  dual-block column, the objective-based fixing of a dual-block or
  transformed column, and symmetry handling (see "Which HiGHS presolve
  reductions are safe"). The reason they are off rather than kept: the
  proof does not cover them, and one of them, the implied equation of a
  McCormick row, would contradict every capacity cut with `m < m_v` at
  `y_v = 1`; whether HPresolve can derive that equation on this model is
  not decided. The cost is in "Cost of the guard" above.
* **Switched off, not proven, pair features (#417):** the C5
  redundant-pair release (no composition argument: its map can change the
  primal part of the kept optimum, see "The pair features next to the
  capacity cut (#417)"), and the stock existence-based reductions after the
  last pair is released (they were already behind the guard's ban). Cost
  in "Cost of the C5 guard".
* **Proven under (A1)-(A5), parallel tree (#434):** at `-j >= 2`, the
  asynchronous loop and the barrier loop: every channel through which
  workers exchange state keeps every tracked point, because the argument
  is universal in the tracked set `W` (no tree-side restriction chooses a
  representative), every existence-based reduction runs on the main thread
  with no worker running, and every limit a worker prunes against comes
  from a point of `M` that the serial acceptance records or beats (see
  "The parallel tree next to the capacity cut (#434)").
* **Not covered, not switched off:** lifting for probing
  (`mip_lifting_for_probing >= 0`, an advanced HiGHS option, off by
  default). The guard does not disable it.
* **Assumptions** (none re-proven here):
  * (A1) exact arithmetic; HiGHS's tolerances are not modelled;
  * (A2) HiGHS's presolve contract: each (V) reduction keeps every point of
    the model it reads, and each (P) reduction keeps an optimal point;
  * (A3) the single-rule certificates of C1.a-C1.e as stated in
    `ll_presolve.h` and `ll_presolve_spec.md`;
  * (A4) a restart presolve drops no constraint of the model rows when the
    cut rows leave the matrix: the model after the restart, without its
    cut rows, represents no point that the model before it excluded. This
    is shown, for the guarded models, for the sites found by reading
    HPresolve that could let a cut row change or remove a model row: a cut
    row
    is never a substitution pivot or an added equation, because it never
    becomes an equation (the implied-equation conversion is off under the
    guard, and the parallel-row reduction skips a cut-row candidate, the
    only other site found that gives a one-sided row a second side, the
    complementarity-row pins aside, which need pairs); so
    `equalityRowAddition`, `sparsify`, `removeDependentEquations` and the
    doubleton and singleton substitutions never use one. A cut row may
    tighten a model row (a parallel-row merge into a model-row candidate),
    which only shrinks the model. Implied column bounds derived from a cut
    row are not used to call a column implied free (`useImplBound`,
    `HPresolve::updateColImpliedBounds`), and explicit bounds derived from
    it stay in the model. That no other HPresolve rule lets a cut row
    remove or loosen a model row is an assumption: the list rests on a
    reading of HPresolve, not on an audit of every rule;
  * (A5) the list in "Tree-side restrictions" and the table of "The pair
    features next to the capacity cut (#417)" are complete: they were
    assembled from the main components and the code paths that write
    bounds, cuts or prunes on pair models, not by tracing every call site
    (the channels of the parallel tree were enumerated separately for
    #434, which also checked the generic separators' reads of node-local
    row bounds, issue #436);
  * (A6) is folded into (A5): since #417 the pair features are classified
    from their code paths, and the one existence-based pair rule without a
    proof (C5) is switched off on this class; what remains assumed is that
    the #417 table is complete, which (A5) states.

## Evidence (2026-11-29, temporary instruments, not committed)

* Harness: a dump of the follower LP after the bilevel presolve, the final
  dual column box of the KKT model and the capacity links, checked with the
  penalty characterisation at sampled leader points (`Z = phi(x)`, the
  tightest admissible incumbent, for the capacity cut). Multiplying every finite
  dual bound by 0.7 produces violations on 15 of the 20 census instances with
  checkable points and on both synthetic instances tried, so the check bites.
* Census on curated-espresso (155 instances, `-t 10 -j 1 -V`): two or more
  representative sources fire on 18 models -- 7 exact-SD gated networks
  (reachability + capacity + C1.d, plus the closed form on 4) and 11 pair
  models (closed form + C1.d). Another 22 carry the closed form alone. Harness
  at 30 leader points on these 18 plus 4 closed-form-only ones: 0 violations
  on the 20 instances with checkable points (`neos-950242_50_50`: every
  sampled point follower-infeasible; `s100_0_100`: no dump within the
  limit). Switching each source off (`bilevel_sd_capacity_bounds`,
  `bilevel_ll_dominated_bounds`, `bilevel_sd_exact_row`,
  `bilevel_derived_dual_bounds`; `-t 120 -j 1`) gives the same optimum
  wherever two arms solve, and no arm's primal bound beats another arm's
  proven dual bound.
* Random synthetic instances: 300 gated networks (exact SD on 244, closed
  form on 196, capacity cuts emitted on 115, all of them together on 57) and
  300 knapsack interdictions with up to two closed-form rows per column and
  C1.d pins: 600 of 600 optima equal the brute force, 0 harness violations.
* The same generator with an idle budget column fixed at a positive value
  (strategy-value cuts off, to separate the two defects), before #183: 8 of
  150 optima wrong with the capacity cut on, all 8 right with
  `bilevel_sd_capacity_bounds=off` -- the single-source gap of step (iv)
  above. After #183 `detect` refuses these structures and all 8 solve to
  the brute-force optimum.
* `synth_sdjoint` (ctest `beers_synth_sdjoint`) is one of the 57 instances
  where everything fires; its control arm halves the capacity bound and
  moves the optimum from 0.5 to 0.667.
