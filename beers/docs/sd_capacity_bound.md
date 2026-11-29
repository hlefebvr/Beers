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

## OPEN (2026-08-26): does the capacity bound compose with LL presolve's C1.d? -- UNSETTLED, default deliberately left ON

Status: **open question, consciously not closed.** Recorded here so nobody
re-discovers it as a surprise, and so nobody "fixes" the asymmetry below by
symmetry without reading this.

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
