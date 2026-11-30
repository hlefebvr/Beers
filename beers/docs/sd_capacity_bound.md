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

## Why the static reachability bound is vacuous (from HighsSdCapBoundCuts.h, file header)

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

## Silent column-space refusal cost debugging time (from HighsSdCapBoundCuts.cpp, reportCapBoundRefusal)

A column-space refusal disables the separator for the WHOLE solve without
saying so; that silence is the exact failure mode the old
`model_ != orig_model_` guard produced, and it cost real debugging time
precisely because nothing announced it -- indistinguishable from "the
feature simply never helped".  Hence the once-per-process report under
BEERS_SD_CAPBOUND_DEBUG (the same pattern existed in the since-deleted
HighsProductMcCormickCuts).

## Cache keyed on mapping generation (from HighsSdCapBoundCuts.cpp, separateLpSolution)

The emitted_M_ cache must be keyed on the mapping generation, not just the
link count: the presolve remap drops a VARIABLE subset each round, so after
a restart position i can denote a different node while the count
coincidentally matches, leaving the cache misaligned.  Bounded damage --
m_new is always recomputed from the current link, so no wrong row is emitted
-- but it silently suppresses useful emissions.
# Staged from kkt_reformulation.h -> sd_capacity_bound.md

## Why the sd-exact gates are what they are (from kkt_reformulation.h, enable_sd_exact_mode)

- leader_binarization_certified(): the structural fingerprint matched and the leader's own cardinality budget Phi <= n (vertex-certifying for the budget polytope), i.e. the STRUCTURE proves the linking vars are implied binary. Declared types in data_ are deliberately NOT consulted: under -r lp-lp only model_ is relaxed while data_ keeps the source declarations, so they say nothing about the relaxation actually solved -- and a genuinely continuous source instance can still be implied binary. Structure is the only sound certificate.
- data_.zero_sum_interdiction_certificate().ok: the leader's own objective genuinely correlates with minimizing the follower's value (independent of the structural fingerprint, which says nothing about the leader's objective) -- dropping complementarity is only sound when this holds too. Every instance tested in the 2026-08 session happened to satisfy both, which is why this gap didn't surface empirically; still real for the general case.

## Eager capacity-bound knob vs the lazy separator (from kkt_reformulation.h, enable_sd_exact_mode)

The eager knob was removed on 2026-10-25 (solver_options, Removed
options). The eager knob was not how the feature is meant to be used: no incumbent exists at BUILD time, and rather than stand up a second heuristic just to invent one, the tightening is done by HighsSdCapBoundCuts during the search -- it reads mipdata.upper_bound, exactly the incumbent the existing heuristic stack (PADM, greedy, rounding) already produces, and re-emits a stronger row on every improvement. Measured: the lazy path alone closes 23 of 24 rndgraph-50/80 stems at 60 s, versus 21 for the eager knob fed a hand-supplied Z.

## Binarization certificate: adversarial review 2026-08-04 (from kkt_reformulation.h, leader_binarization_certified)

Each guard has a concrete counterexample (adversarial review, 2026-08-04; regression tests in beers/check/TestSdCertRefusal.cpp): a second UL row `sum y <= 0.5`, a fractional Phi = 0.5, and a linking box [0.4, 1] each let the old check fire and produce a wrong proven-"Optimal" or a false "Infeasible" on the default path.

A related latent bug in the Phi guard: Phi (the leader's cardinality budget, via find_leader_budget_row) was once conflated with Consensus::budget = floor(gate budget rhs), which is the FOLLOWER's resource budget (Lambda). Unrelated quantities that happen to look similar; the bug was masked in every tested instance because Lambda is always small relative to num_linking_variables, so the guard trivially passed either way.

## Laminar/TU essay behind the UL-row checks (from kkt_reformulation.h, leader_binarization_certified)

Integrality must hold over the WHOLE UL block on the linking vars, not just the one budget row: any touching row can cut the box+cardinality polytope and make every attainable vertex fractional (a second `sum y <= 0.5` beside `sum y <= 1` does exactly that -- binarizing then cuts off the true optimum while still reporting "Optimal"). But refusing on the mere EXISTENCE of further rows would be too blunt: nested integer budgets (`sum y <= 1` and `sum y <= 2`, or a global budget plus per-region budgets) keep every vertex integral. The certified class is totally unimodular by the standard laminar-family argument. Overlapping non-nested supports may still be TU (interval matrices), but laminar is the class certifiable cheaply -- refusing there is conservative, never wrong. A row mixing linking with pure-leader or follower columns couples y to coordinates whose vertex values need not be integral in y, hence the only-linking-vars leg.

Why the coefficient/rhs comparisons are exact (==), not eps-tolerant: data_.A/data_.a come straight from the MPS parse and no presolve rewrites them, so genuine unit rows compare exactly. An eps window would admit rows perturbed by up to nnz*eps in aggregate, and once that outgrows HiGHS's MIP feasibility tolerance (1e-6 -- reachable around 1000 nonzeros at a 1e-9 eps) a binding budget row silently loses one interdiction unit while still reporting "Optimal". Refusing the perturbed row costs only the sd-exact speedup. The [0,1] box check keeps its eps because an integer-typed column's bounds are rounded at the MIP feasibility tolerance, which absorbs a 1e-9 perturbation instead of accumulating it.

## Exact-SD-row validity essay (from kkt_reformulation.h, add_exact_sd_row)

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
`min(M_v, closed form)` on `h_v` in `add_exact_sd_row`, `min(M_v, M'_v)` in
the capacity cut, the C1.d zero pins next to both). Separate existence
arguments do not combine for free; this section proves that the
combinations the code can build do combine. Each statement is marked
**proven**, **sketch** or **open**.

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
  leader entry, by `build_sd_row_spec`) form a separate block whose optimal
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
| reachability + closed form on the same `h_v` | `add_exact_sd_row` column bound | **proven**: the closed form fires only on cap rows of nodes that are never a tail (`col_neg = 0`), where `R(v) = {v}` and both bounds equal `w_v`; the seed already satisfies it, and the operator covers it anyway |
| reachability + capacity on the same `h_v` | capacity cut, `min(m_installed, cap)` | **proven** (seed, then step (i)); step (iv) uses the idle-column conditions that `detect` enforces since #183 |
| reachability on `h_v` + capacity or closed form on another `h_w` | whole SD block | **proven**: the composition lemma with seed = reachability on `P'` |
| any of the above + C1.d pins on `mu_ub(a_v)` | facts table, SD block | **proven**: the seed is derived on `P'`; step (i) and the closed form never raise a pinned `mu` |
| closed form + closed form on the same column | facts table | **proven** (operator) |
| closed form + C1.d on the same witness row | `apply_dominated`, `absorption_certified` | **proven**: apply the C1.d shifts first, then the closed-form operator. `absorption_certified` (the shifted dual already meets the closed form) is therefore sufficient but not needed. The argument covers only witness bounds that the closed form stamps as representative-valid, so `absorption_certified` stays as a guard |
| closed form + C1.d lower-bound side | facts table | **proven** disjoint: an lb witness has a negative coefficient, so the closed form declines every row of that column |
| any + C1.a, C1.b, C1.c, C1.e pins | facts table | **proven** (universal, downward or independent, given each rule's own certificate) |
| any + lambda-probe pins, C3 and C5 in HPresolve, HiGHS propagation | tree, presolve | **proven**, for two different reasons. The lambda-probe pins, C3 and propagation are valid for every feasible point of the current model, so they hold at the constructed certificate. C5 is an existence argument (it maps every feasible point of the model it runs on to one with the released `lambda` at 0); it is sound here because of the order: it runs in HPresolve on the model that already carries every restriction above, so the image of a certificate still satisfies them. C5 needs complementarity pairs, so it does not run on the exact-SD model and never meets the capacity cut |
| any + strategy-value cuts | root and tree cuts | **proven**: they involve primal columns only and hold at every bilevel-feasible point (given #181) |
| capacity cut + existence-based reductions on the exact-SD model (presolve dual reductions, symmetry handling, restart presolve) | presolve, tree, restarts | **sketch, not proven**: see the next section |

The verdicts are conditional on each rule's own single-source certificate
(C1.a-C1.e as stated in `ll_presolve.h` and `ll_presolve_spec.md`), which #182
did not re-prove except for the closed form, the reachability bound and the
capacity bound.

## The capacity cut after existence-based reductions (sketch, not proven)

The capacity cut is optimality-valid: at a leader point with
`phi(x) <= Z` it holds at SOME optimal follower dual (the one step (i)
produces), not at every one. A reduction that is itself existence-based
keeps only some of the certificates of the model it acts on, and the two
choices need not meet.

**The certificate.** A model-feasible tuple at `x` consists of the follower
primal `z`, the dual `(lambda, mu)` and the McCormick columns `u_v`
(`u_sd_v` in `add_exact_sd_row`: `u_v >= 0`, `u_v - h_v + M_v y_v >= 0`,
coefficient `-1` in the SD row). In the exact-SD model every model-feasible
tuple at a binary `y` is an optimal primal-dual pair: `h_v <= M_v` (column
bound) gives `u_v >= h_v (1 - y_v)`, so the SD row gives
`dl'z >= ` (dual objective of `(lambda, mu)`) `>= val P(x) >= dl'z`, by
weak duality for the follower LP as the model writes it, which has the
value of `P(x)`. Hence `z` is optimal, the dual is optimal, and
`u_v = h_v (1 - y_v)` at every node. Such a dual lies in `L*(x)` as defined
in the Setting if it has `lambda_r >= 0` on every row that C1.b flipped to
`=`: the KKT model gives such a row a free dual column (`ll_presolve.h`,
`row_sense_flipped`), while a C1.c-flipped row has `lambda_r >=` its pin
`> 0` anyway. So `S(x) ∩ L*(x) = S(x)` for every set `S(x)` of
model-feasible tuples when C1.b flipped no row of the model (or the kept
tuples have `lambda_r >= 0` there); otherwise only the intersection is
known to be nonempty.

**Sufficient condition (proven).** Let a reduction keep, at the leader
point `x`, the set `S(x)` of model-feasible tuples (with the restrictions
above already in the model). Step (i) lowers `h_v` and `mu_lb(a_v)`
together by their minimum and, to keep the tuple a certificate, sets
`u_v := h_v (1 - y_v)` with the new `h_v`. The capacity cut is safe after
the reduction if, at some optimal leader point `x` that the reduction keeps,
`S(x) ∩ L*(x)` is nonempty and closed under this move at every node.
Requiring nonemptiness at every `x` would be stronger than needed, and
false for ordinary dual fixing, which may remove every certificate at a
non-optimal `x`. Proof: take any `d` in `S(x) ∩ L*(x)` and apply step (i)
at every node `v`; the result stays in `S(x) ∩ L*(x)`, and steps (ii)-(iv)
hold at it because they hold at every optimal dual, so the cut holds at a
kept certificate of an optimal `x`. So only the step (i) move has to
survive the reduction. The condition speaks about one order: the reduction
first, the cut after it.

**Reductions that act on the exact-SD model besides the cut.** Two classes
meet the condition outright, relative to the earlier capacity cuts they
read, as long as those cuts are in their emitted form (a returned cut row
that the restart presolve transformed is not covered; see "Not proven").
In both, `S(x)` is every model-feasible tuple at `x` that satisfies
the earlier capacity cuts the reduction read; the reduction keeps all of
them (the cutoff-based class whenever `x` beats the cutoff; below), and
the proof of the sufficient condition needs no more than a kept set. This set is closed under the step (i) move. The move keeps
every bound (see step (i)), stationarity, the McCormick rows and the SD
row, so it maps a model-feasible tuple to a model-feasible one. It changes
no primal column, so the strategy-value cuts, which involve primal columns
only, still hold. The lambda-probe pins and C3 need complementarity pairs
(`HighsLambdaProbe.h`; `complementarityBoundTighten` and
`complFreeDualUbPass` in HPresolve), which the exact-SD model does not
register, so they do not act in this class. The image also satisfies
every earlier capacity cut in its emitted form: at a model-feasible tuple
`u_v = h_v (1 - y_v)` (for the image by the move's definition), so the cut
`u_v - h_v + m y_v >= 0` reads `y_v (m - h_v) >= 0`, and the move does not
raise `h_v` (see also "The two orders at a restart"; a returned cut row
that the restart presolve transformed falls under "Not proven"). So the
image is again in `S(x)`. The set meets `L*(x)`: the proven combinations
supply a model-feasible tuple whose dual lies in `L*(x)`, and its step (i)
image satisfies the earlier capacity cuts as well.

* **Valid for every feasible point** (domain propagation and probing,
  whose objective-propagation part belongs to the cutoff-based class,
  clique fixings, infeasibility conflicts, the generic cut separators (which read the
  global domain, so cutoff-derived bounds make them cutoff-based as well),
  the
  strategy-value cuts and, vacuously here, the lambda-probe pins and C3).
  They remove no model-feasible tuple that
  satisfies the cuts they read. Infeasibility conflicts (dual proofs over
  every LP row) and, after a restart, propagation of the returned cut rows
  (propagation on) and the restart presolve's probing can read
  capacity-cut rows, so they may also remove tuples that an earlier
  capacity cut removes. The step (i) image satisfies every earlier capacity
  cut in its emitted form (above), so the kept set is still closed under
  the move. The strategy-value cuts hold at every bilevel-feasible
  point, and every model-feasible tuple is one (its `z` is optimal, above).
* **Cutoff-based** (reduced-cost fixing, objective propagation, cutoff
  conflicts). They remove no model-feasible tuple that satisfies the cuts
  they read and whose leader objective is below the cutoff. Reduced-cost
  fixing and cutoff conflicts use LP duals over every LP row, cut rows
  included, so, as in the first class, they may also remove tuples that an
  earlier capacity cut removes. The capacity path is published only for
  zero-sum models (`publish_capbound_links` needs
  `zero_sum_interdiction_certificate().ok` with a positive ratio and no
  leader objective terms `cu`), so every model-feasible tuple at `x` has
  leader objective `obj_ratio * phi(x)` (its `z` is optimal). Either every
  tuple at `x` reaches the cutoff (then `x` is no better than the incumbent
  by more than the cutoff tolerance, where
  `upper_limit = upper_bound - feastol` for a non-integral objective (for an
  integral objective with integral scale
  `s` = `objectiveFunction.integralScale()`,
  `floor(s*upper_bound - 0.5)/s + feastol`, which by
  integrality cuts off no better point), and
  losing any of its tuples is harmless, also at equality with the
  incumbent), or none does and none is removed on objective grounds. In the
  second case no tuple at `x` that satisfies the cuts they read is removed,
  so the kept set again contains every model-feasible tuple at `x` that
  satisfies the earlier capacity cuts, and it is closed under the move as
  in the first class.

The remaining three classes are existence-based.

* **HiGHS presolve dual reductions** (dual fixing, dominated columns, and
  the dual implied-integer and implied-equation detection of HPresolve:
  `isImpliedIntegral` and `isImpliedInteger` read the dual-implied row
  bounds only when their local `dual_implied_ok = !hasComplementarity()`
  holds, and the implied-equation conversion tests `!hasComplementarity()`
  directly; the exact-SD model registers
  no complementarity pairs, `add_complementarity_pairs` returns early in
  `sd_exact_mode_`, so these rules are active here, and so is the
  dominated-column rule, which stands down under complementarity or when
  its presolve rule is switched off). The initial presolve runs on the
  model without the lazy cuts. A restart presolve runs on a model that carries the cuts in
  the LP at the restart as ordinary rows (`performRestart`,
  `appendCutsToModel`; see the restart bullet). The dual-block columns
  `h`, `mu`, `p`, `q` sit in stationarity equalities and `u_v` has
  opposite locks (McCormick and SD row), so dual fixing and the
  dominated-column rules should not fix them. This comes from reading the
  rule preconditions, not from an audit of every HPresolve rule.
* **Symmetry handling.** The exact-SD model has binaries and no
  complementarity pairs, so it passes the symmetry gate in
  `HighsMipSolverData::runSetup` (`num_binary > 0` and no pairs;
  `mip_detect_symmetry` defaults to true). Orbital fixing and orbitopes keep
  at least one solution of every orbit, an existence argument. Detection
  starts on `presolvedModel` at the top of the root evaluation (label
  `restart:` in `evaluateRootNode`, before the root LP) and finishes after
  the root cut loop. Before the first restart the lazy cuts live in the cut
  pool and are not part of the detected model. Every restart, root or tree,
  re-enters the root evaluation and runs detection again on the
  restart-presolved model; by then the restart presolve has moved the
  surviving cut rows back into the cut pool (end of `HPresolve::run`), so
  the cuts are not in that symmetry graph either, but reductions they
  caused in the restart presolve (a column bound tightened from a cut row,
  for example) are. `cap_v` depends only on
  `(w_v, outdeg_v, M_v, Z, Lambda)`, so a permutation that maps the link
  `(u_v, h_v, y_v)` of `v` to the link of a node with the same five values
  maps the cut of `v` to that node's cut. That the detected generators do
  this is not proven. Symmetry handling can fire together with the cut: on
  the vendored `tree-25_1-3-3_001` the detection finds 5 generators and the
  same run emits 19 capacity cuts (`rndgraph-25_1-3-3_002`: 6 generators,
  0 cuts emitted). On `synth_sdjoint` the `-V` log has no symmetry line.
* **Restart presolve.** At a restart, root or tree
  (`HighsMipSolverData::performRestart`), the cuts in the LP at that moment
  are first appended to the model as rows
  (`postSolveStack.appendCutsToModel(numCuts)`; the model is rebuilt from
  `getLp().exportLp(...)`), and HPresolve runs on that model, so it acts on
  a model that already contains them: cut before reduction. The capacity
  cuts get no special treatment here. They are ordinary cuts of the pool
  (`addCut` with propagation off) that enter the LP when violated and can
  leave the LP and age out of the pool like any cut; `shrinkProblem`
  rebuilds the cut pool empty, so a capacity cut that is in the pool but
  not in the LP at the restart is dropped. Presolve does not use a cut row
  to declare a column implied free (`updateColImpliedBounds`), but it may
  tighten a column bound from it, and the clique table extracts no cliques
  from cut rows (`HighsCliqueTable::extractCliques`). Otherwise HPresolve
  treats a cut row as a model row (equation conversion, substitution pivot,
  merge into a parallel model row, locks for dual fixing and dominated
  columns); such effects stay in the model after the cut rows leave it. At
  the end of `HPresolve::run` the surviving cut rows, in their presolved
  form, leave the matrix and become ordinary cuts of the new pool, with
  propagation on (`addCut` there), whereas the separator adds them with
  propagation off. After the restart the separator re-emits
  its cuts on the links remapped through the restart presolve
  (`HighsMipSolverData::remapCapBoundLinks`, identity-mapped columns only;
  the separator's cache is keyed on the mapping generation), so the
  re-emitted cuts follow the reduction: reduction before cut.
  `synth_sdjoint` takes one restart with cuts on both sides
  (`BEERS_SD_CAPBOUND_DEBUG=1`): 4 and then 5 rows before it, 5 of 7 links
  survive the restart presolve (2 dropped as transformed or removed),
  3 rows after it.

**The two orders at a restart.** The sufficient condition covers only the
reduction-before-cut order. The cut-before-reduction order rests on a
different property: the restart presolve keeps an optimum of the model it
sees, which includes the cut rows. The argument for it is short. If the
cuts were valid before the restart, the model with the cut rows keeps an
optimum of the bilevel problem, so a presolve that keeps an optimum of the model it sees keeps an
optimum that satisfies the old cuts; nothing about the cut is needed
beyond its validity before the restart. The step (i) image of a kept tuple
also satisfies the old cuts in the emitted form in which
`appendCutsToModel` adds them: at an optimal `x`, steps (i)-(iv) give
`h_v <= min(m_installed, cap_v)` with `cap_v` evaluated at `phi(x)`, which
is at most the bound of every cut emitted at an incumbent value
`Z >= phi(x)` (`cap_v = w_v + Z max(outdeg_v/Lambda, 1)` grows with
`Z`), and the move sets
`u_v = h_v (1 - y_v)`. So the old cut rows, as appended, do not obstruct
the closure condition for the re-emitted cuts; a returned cut row that the
restart presolve transformed is not covered and belongs to the open
closure condition for the restart presolve (see "Not proven"). Those re-emitted cuts are
then the reduction-before-cut order again, with the restart presolve as
the reduction. So, beyond the validity of the cuts before it, the restart needs two
things: the presolve contract (it keeps an optimum of the model it sees,
and the model it returns, without the surviving cut rows, still maps by
postsolve into the model before the restart, so a returned cut that later
ages out only relaxes towards that model), and the closure condition for
the restart presolve, which is open like that of the initial presolve. The
presolve contract is HiGHS's and is not re-proven here; its second part is
stock HiGHS behaviour, in particular where a cut row converted to an
equation is added into a model row (`equalityRowAddition`), and it stays
inside "sketch, not proven".

**Not proven.** The closure condition is not proven for any of the three
existence-based classes. It is open in particular where presolve changes
the stationarity rows (substitution or aggregation through them) or drops
some links: dropping the cut of a link only weakens the model, but for a
surviving link the step (i) move need not be a move of the reduced model
once its rows are transformed. The same holds for a returned cut row
that the restart presolve transformed: the emitted-form argument (at a
model-feasible tuple the cut reads `y_v (m - h_v) >= 0`) does not carry
over to it, so propagation, conflicts and reduced-cost fixing that read
such a row after the restart are not covered either. The fuzzing (300 gated networks, capacity
cuts emitted on 115, with presolve, symmetry handling and restarts left at
their defaults) found no wrong optimum and no harness violation; that is
evidence, not a proof.

## Status for the paper

* **Proven:** every combination in the table of representative dual bounds
  except its last row (penalty characterisation, composition lemma, closed
  form as a downward operator, reachability as a seed that survives C1.d),
  the capacity cut's own steps (i)-(iv) on the gated-network class that
  `detect` accepts since #183, the sufficient condition of the previous
  section, and that reductions valid for every feasible point meet it, and
  cutoff-based reductions meet it whenever an optimal leader point beats
  the cutoff (otherwise the incumbent is already optimal, up to the cutoff
  tolerance), both relative to the earlier capacity cuts they read, in
  their emitted form (at a
  point that beats the cutoff both keep every model-feasible tuple that
  satisfies those cuts, and the step (i) image satisfies them).
* **Sketch, not proven:** the capacity cut composed with the
  existence-based reductions, that is, HiGHS presolve dual reductions,
  symmetry handling and restart presolve. At a restart both orders occur:
  the cut before the reduction (needs the presolve contract only, which is
  not re-proven here) and the reduction before the re-emitted cut (needs
  the closure condition, which is open). This includes the returned cut
  rows that the restart presolve transformed.
* **Conditional:** the single-rule certificates of C1.a-C1.e are taken from
  `ll_presolve.h` and `ll_presolve_spec.md` and are not re-proven here.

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
