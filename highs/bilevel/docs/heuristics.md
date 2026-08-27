# Heuristics

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged: root/node heuristics (from source comments)

## FJ design rationale + decision experiment (from bilevel_fj.hpp, file header)

The pull-based FJ variant evaluates each sampled variable's exact 1-D
weighted-violation minimizer fresh over the breakpoint-candidate set, and it
survives dense KKT matrices where push-based score maintenance collapses.
GLS weight bumps + an uphill kick escape local minima; a soft
objective-cutoff row armed at the incumbent provides improvement pressure;
restarts from every feasible polish walk tie plateaus.

Decision experiment (offline prototype, 2026-07-15): finds exact optima
where root rounding fails (interdiction55-10), feasible incumbents on
tree/rndgraph, plateau-walk improvements; sparse families only.

## FJ event sweep complexity (from bilevel_fj.hpp, best_jump())

The analytic event sweep is O(E log E) per jump with
E = O(col nnz + pairs of j), against O(E^2) for evaluating every candidate
from scratch -- this is what makes dense KKT columns affordable, and the
old 64-candidate subsample cap is gone.

## Rounding: integer-column bug history + LPCC framing (from bilevel_rounding.hpp, file header)

Before integer columns were handled, the polish LP silently relaxed them
and "rounding" returned the fractional root LP point itself, which the MIP
solver then rejected -- wasting the manager's single injection.

The heuristic is the relaxation-driven recovery step of LPCC
branch-and-cut (Yu-Mitchell-Pang) recast as a root heuristic, and the
control any FJ-style side-pattern generator has to beat.

## Rounding: one-sided pin detail (from bilevel_rounding.hpp, decode/apply)

bv == 0 on the lower side reproduces the historic [0,0] fix: lb is
already 0.

## PADM eps-optimality certificate: full argument + fire rate (from padm_heuristic.hpp, improvement phase)

1. The infeasibility must come from the 1st solve. The 2nd (dual) solve
   can also set INFEASIBILITY_DETECTED and break the loop, and that says
   nothing about the HPR -- hence infeasible_from_1st_.
2. The 1st model must be a RELAXATION of the bilevel feasible set. It has
   no dual columns at all (ModelBuilder::hpr builds exactly
   num_primal_vars x num_primal_constraints), so the KKT model's static
   SD / VI block -- whose rows live in the [primal|dual] space -- cannot
   appear here, and the lambda-derived localization layers that once could
   shrink it are gone. What DOES still restrict it is
   apply_padm_integrality, which imposes integrality on the certified
   integer columns for embedded and portfolio instances. That is sound
   only because those columns are integral at every bilevel feasible
   point, so none is removed. Any FUTURE 1st-block restriction must meet
   the same standard: one that merely helps the heuristic (a node bound
   fixing, a heuristic-only cut) would silently invalidate this bound, and
   PadmPortfolio::run consumes it to break workers out of their
   improvement ladder.
3. A cut must actually be in force (improvement_rounds_ > 0).

Expect this to fire rarely. Infeasibility requires
(incumbent - HPR_opt) / |incumbent| < eps, i.e. the incumbent must already
be within eps (1e-2) of the HPR optimum -- and the HPR is looser than the
tree's own root bound. Measured on the 2AP05 family: it fired once in 277
attempts, on the single instance that solves at the root with 0 nodes; the
other 23 would have needed eps between 4% and 217% (median 75%). A real
certificate, but one that appears only when the relaxation is already
tight.

## PADM improvement-round localization removal (from padm_heuristic.hpp, begin_improvement_round())

The round used to also LOCALIZE around the incumbent -- a relative box on
the upper-level x, or the incumbent's decisive complementarity pattern
fixed into both models, each relaxed and finally dropped by a recovery
path when it made a model infeasible. Both were removed 2026-08-10 after
the full-set benchmark the option's own docs had been asking for: on 188
instances (95 mixed-integer + 69 interdiction + 24
assignment-interdiction, root node only) the pattern was byte-identical to
plain on every instance measured -- a pure no-op -- and the box won
nothing while losing on several, worst on interdiction.

That is the expected outcome rather than a surprise. In a KKT
reformulation the complementarity pattern IS the decision, so fixing the
"decisive" pairs leaves only near-degenerate slack to search; and
restricting the neighbourhood while simultaneously demanding a strictly
better objective pushes on the very reason an improvement round already
struggles to move at all. The recovery machinery -- expand x10 twice,
then drop -- was itself the tell: a neighbourhood that has to be
dismantled to make progress is not buying locality.

Removing them also makes the eps-optimality certificate unconditional:
nothing can shrink the 1st model any more, so its feasible set is the HPR
plus the objective cut, by construction.

The scalar shared_incumbent_->best(g_ub) overload is used there because
the vector-returning one existed for localization, which is gone --
copying two solution vectors under the bus mutex (shared with the FJ
lane's publishes) only to discard them would be pure overhead on every
improvement round of every worker.

## PADM per-pair weights: derivation vs the uniform identity (from padm_reformulation.hpp, set_penalty_weights())

The uniform penalty enters update_1st through the dual-feasibility
identity gap = -[(C^T lambda)^T x + dl^T y] + const, which only exists for
a single scalar weight. Per-pair weights instead expand the
strong-duality gap into its complementarity products (see the short form
in code); the expansion stays linear per block (the other block fixed),
so both models remain LPs and the warm primal-simplex economics survive.
With all weights 1 the mode is mathematically equivalent to the uniform
path (same argmins at dual-feasible lambda); the uniform code path itself
is untouched when no weights are set.

## PADM MIP-start feasibility elaboration (from padm_reformulation.hpp, impose_integrality())

The LP alternation re-solves warm off the basis the Highs instance retains
between calls, but a MIP solve cannot reuse a basis or a tree -- each
iteration is a fresh branch-and-bound. The MIP-start seed stays feasible
because the only edits between solves are to the OBJECTIVE (update_1st
rewrites coefficients; add_or_update_objective_cut only moves a rhs that
the previous point already satisfied), so the feasible set never shrinks
under it -- every re-solve therefore opens with an incumbent for pruning.

## Low-open rescue fires only on a genuine stall, not on a time-out

The low-open fallback re-runs PADM once from the scale-aware start when the
first attempt produced no point. Its old trigger was
`best_upper_bound() >= 1e40` alone, which cannot distinguish the two ways an
attempt can produce nothing:

* `MAX_PENALTY_PARAM_REACHED` -- the penalty ladder stalled. Restarting from a
  different start is exactly the remedy, and this is the case the rescue was
  written for (xuLarge).
* the attempt simply ran out of its `0.1 * TL` cap mid-solve. Here the rescue
  rebuilds the whole PADM instance and burns a SECOND full cap.

The trigger now also requires `MAX_PENALTY_PARAM_REACHED`.

Measured on `bab2_0_100` (`HBS_PADM_DEBUG`): `attempt1 iters=0 exit=Time limit
reached`, then the rescue runs 29.7 s and also completes **zero** ADM
iterations. 59.5 s of root heuristics for nothing. Same on `bab6_0_100`
(59.0 s) and `atlanta-ip_0_100` (58.4 s). The failure is structural rather than
unlucky: a model too large to complete a single ADM iteration inside the cap
will not complete one at a different penalty parameter either.

Risk scan (11 instances): a no-op wherever attempt 1 succeeds or genuinely
stalls -- xuLarge, the family the rescue exists for, is untouched. The only
behaviour change observed anywhere is `atlanta-ip_0_100`, which times out with
no incumbent either way but now explores 1223 nodes instead of 1041, spending
the returned time on search.

## PADM root-mode default sweeps (from app/RunHighsBilevel.cpp, option defaults)

padm_mode default 3 (objective-cut improvement rounds): mode-1 points are
barely feasible and rarely prune; mode 2 lands within a few percent of the
optimum for ~2 extra ADM iterations; mode 3's rounds re-solve off warm
bases and get within a fraction of a percent at the same wall cost -- see
the sweeps in the padm-root commits.
# Staged from kkt_reformulation.hpp -> heuristics.md

## FJ default flipped to OFF, 2026-07-30 (from kkt_reformulation.hpp, setup_root_heuristics)

Measured with the complementarity-propagation fix in place, -j 1, -r lp-lp -R -I:

| instance | default | FJ+rnd-nodes off |
|---|---|---|
| interKP-400-100-4-1 | 20.48s | 16.49s (-19%, same 18022 nodes) |
| 2AP05-1 | 13.25s | 9.25s (-30%, same optimum) |
| tree-50_1-5-5_007 | primal 31 | primal 28 (BETTER incumbent) |

FJ was dry or negative on every one of 11 instances tried, spanning interKP/interdiction/tree/rndgraph/general20/2AP05 -- including tree-50, where paying for FJ cost enough throughput to end on a WORSE incumbent, and including interdiction55-10, the instance the old header rationale cited as FJ's win case (now solved in 0.6 s with a bit-identical tree either way, i.e. that justification was stale). Kept in the build and one flag away (HBS_FJ=1) rather than removed: the evidence is single-instance-per-family at -j 1, and FJ also runs as a parallel bus lane at -j >= 2, a regime the study did not cover. Re-enable + re-measure before trusting it again.

## PADM 1st-block integrality: default, no knob (decision 2026-08-04) (from kkt_reformulation.hpp, apply_padm_integrality)

User decision 2026-08-04: a heuristic exists to produce FEASIBLE points, and implied binarity of the leader BUDGET polytope does not survive into PADM's 1st-block polytope (the HPR couples x to the follower rows, plus objective cuts / trust regions cut it further), so explicit integrality is the only mechanism that delivers integer-feasible linking vars -- at the price of a small MIP per 1st-block solve, warm-seeded with the previous iterate (see impose_integrality).

## PADM's 2nd block adopts the KKT model's dual column bounds (2026-08-25) (from kkt_heuristics.hpp, apply_padm_dual_bounds)

PADM's 2nd block IS the lower-level dual block -- `dual_lower_level_native`,
same `InstanceData`, offset 0 -- but it is built FREE-RANGED, while `model_`
carries a whole family of committed dual-column facts by the time the
heuristics run:

* LL presolve's dual-side ZERO PINS: dead rows, released bounds,
  duality-fixed opposite sides, elastic lambda 0-pins (`apply_dual_side`) and
  C1.d dominated bounds, BOTH sides (`apply_dominated`);
* FINITE upper bounds: `lambda_fbbt_commit` (C3 stationarity FBBT),
  `derive_and_apply_lambda_bounds` (closed form), `add_exact_sd_row`'s
  oracle/capacity `M_v` column bound, `compute_slater_dual_bounds` under
  `HBS_SLATER=apply`.

Each says the model keeps ONE dual representative and drops the others. Left
free, the alternation converges to whichever one its own LP lands on, and the
candidate is then rejected at the user-solution gate on a dual bound
violation. `repairAtFixedPrimal` can often rebuild it, but not always -- its
closure guard refuses on some models -- and it is not free either.

The fix is a WHOLESALE bound copy at PADM-build time, not a replay of the
presolve appliers. Replaying covers only the zero pins, and the appliers have
side effects (they double-count the presolve statistics and re-decide the
C1.d skips against the other model's bounds, i.e. reintroduce the very
disagreement being closed). Applied as an INTERSECTION so it can never loosen
a bound -- in particular never clamps an `=`-row lambda the KKT model leaves
free. Ordering is safe by construction: every source runs in `build_model()`
or the solver setup phases, all before `Highs::run()`, hence before any PADM
instance is built in the root callback.

SOUNDNESS SCOPE: the capacity/SD-exact `M_v` is optimality-valid, not
globally valid -- it retains an optimum, not every KKT point. Acceptable here
ONLY because PADM's output is a candidate `addIncumbent` re-certifies. Do not
reuse this copy where the duals must be valid at every KKT point.

Measured (`HBS_DETERMINISTIC=1`, sequential, pinned binary + .so, TL 300):

* `OR30x250-0.25_9.dat-0`: 7 injections carried a pin violation and each one
  had to be rescued by the repair LP; now 0 violations and `usersol-repair`
  7 -> 0. Primal 48445.55 -> 48438.70.
* `OR30x500-0.25_2.dat-50`: 6 -> 0 violations, `usersol-repair` 1 -> 0, same
  primal.
* `tree-50_1-5-5_007` -- the case the GENERALIZATION exists for: the miss is
  a finite `M_v` bound, not a pin (`0 LL-presolve pins`, max 1), and the
  repair LP is unavailable (`closure guard refused`), so the candidate was
  discarded outright. Adopting 98 of 336 bounds (49 pins + 49 finite ubs)
  removes the rejection; P-D integral 0.887 -> 0.883, same optimum, same tree.
* Root PADM trajectory (`iters`/`penalty_updates`/`improvement_rounds`) is
  unchanged on every instance measured: the bounds change which dual
  representative is reached, not how.

Known cost, and the reason this is an empirical question rather than a free
win: restricting the dual block CAN cost PADM a point. On
`neos-4722843-widden_50_50` node run 3 used to produce an incumbent of 9997
and now produces nothing. Net zero there -- that candidate was rejected by
the gate anyway (`bound = 200`, `no dual completion within the tolerance`) --
but the mechanism is real.

NOT covered: `cmflsp50-24-8-8_0_100`'s violation is a `[greedy-root]`
candidate against a finite lambda ub (max 2829.8), i.e. the same bug class on
the GREEDY side. `HBS_GREEDY_DOMBOUND_RELEASE` releases the C1.d dominated
ubs in greedy's private follower LP but nothing tells it about the finite
bounds. Open.

## The greedy lb side: the dual SHIFT (2026-08-26) (from bilevel_greedy.hpp, build_follower / extract_duals)

`HBS_GREEDY_DOMBOUND_RELEASE` used to cover the C1.d-dominated UPPER bounds
only. C1.d also pins the multiplier of dominated LOWER bounds, and
`extract_duals` reads `mu_lb` off the same reduced costs (`max(0, rc)`), so the
lb side had the identical exposure -- and a bigger one, because a follower
variable sitting at its lower bound is the COMMON case, which is exactly when
that multiplier is nonzero.

THE TWO SIDES ARE FIXED DIFFERENTLY, and the reason is measured.

* **ub: open the bound.** `y_j <= +inf` in greedy's private LP makes the
  discarded multiplier structurally unreachable. Nearly free, because `y_j` at
  its UPPER bound is the rare case, so the optimal basis barely moves.
* **lb: shift the dual.** `extract_duals` applies the proof's own step,
  `lambda_r' = lambda_r - mu_lb_j/a`, `mu_lb_j := 0`, to what the LP returned.
  The LP is untouched.

Opening the lower bound is equally SOUND -- detection required `t_hi/a >= lb_j`
on a witness row with `a < 0`, so every leader point in the box has
`t(x)/a >= t_hi/a >= lb_j`, the row keeps `y_j >= lb_j` by itself, the optimal
value is unchanged and the minimisation stays bounded. It was built and
measured. It is what a variable SITS ON that makes it expensive: removing that
bound moves the vertex the simplex lands on, and on the instances where greedy
carries the solve that is a disaster --

| open the lb instead | before | after |
|---|---|---|
| `ex9_0_100` | 29.5s, greedy-root 81.0 accepted, 0 nodes | 62.9s, **greedy-root finds nothing in 30.7s**, 1 node |
| `ex10_0_100` | 106.1s, 0 nodes | 177.3s, 1 node |

The shift has no such exposure: same LP, same basis, same primal, only the dual
vector moves -- and it moves onto exactly the representative the model kept.

WHY THE SHIFT IS EXACT, not a tolerance-grade repair. Column `j`'s row of
`D^T lambda - mu_lb + mu_ub = d_l` receives `a*lambda_r - mu_lb_j` before and
`a*lambda_r' = a*lambda_r - mu_lb_j` after; a witness row is a SINGLETON in `y`
so no other column's row moves. `a < 0` on every lb witness row -- that sign is
what put it on this side -- so the shift is `>= 0` and `lambda_r' >= 0`.
Complementarity survives: a strictly positive shift needs `mu_lb_j > 0`, which
forces `y_j = lb_j`, and feasibility then gives
`y_j >= t(x)/a >= t_hi/a >= lb_j = y_j`, collapsing the chain and making row `r`
TIGHT. And the model's own ub on that lambda column cannot be broken:
`apply_dominated` commits an lb pin only when the witness ub is `+inf` or
GLOBALLY valid, and a globally valid bound holds at every KKT dual.

MEASURED (`HBS_DETERMINISTIC=1`, sequential, pinned binary + `.so`, TL 300,
`-r lp-lp -j 1`), the case this exists for:

| `sing326_0_100` | greedy-root | time | nodes |
|---|---|---|---|
| C1.d ub only | 7717674.8012 accepted | 12.14s | 0 |
| \+ C1.d lb, nothing on the lb side | 7717674.8012 REJECTED (`bound = 2.232e+04`) | 151.11s | 15 |
| \+ C1.d lb \+ lb release | 7717674.8012 accepted | 11.81s | 0 |
| \+ C1.d lb \+ lb SHIFT | 7717674.8012 accepted | 12.10s | 0 |

Greedy finds the EXACT optimum in all of them; the second row throws it away.
`repairAtFixedPrimal` does run there and gets a stationarity residual of 0, but
the re-derived point misses the gate by `bound = 1.277e-06` / `row = 2.624e-06`
-- just over `mip_feasibility_tolerance` -- so the rescue fails and the
candidate is discarded. 2546 lb pins are involved on that instance.

The shift is also the GENTLER perturbation of the two, measured on the
`round-polish` channel above: it leaves the node count identical to the
do-nothing arm wherever that arm was healthy -- `nursesched-sprint02_0_100` 702
= 702, `ex9_0_100` 0 = 0, `ex10_0_100` 0 = 0 -- while the release re-rolled all
three (2312, 1, 1). Zeroing a multiplier the model has no column for, and
paying for it on a lambda the model does have, apparently does not flip which
side the sigma decode picks; moving the vertex does.

| | ub only | \+ lb, nothing | \+ lb \+ release | \+ lb \+ SHIFT |
|---|---|---|---|---|
| `sing326_0_100` | 12.14s / 0 | 151.11s / 15 | 11.79s / 0 | 12.10s / 0 |
| `sing44_0_100` | 12.15s / 0 | 19.48s / 0 | 12.63s / 0 | 13.07s / 0 |
| `ex9_0_100` | 28.50s / 0 | 28.78s / 0 | 61.46s / 1 | 28.64s / 0 |
| `ex10_0_100` | 104.55s / 0 | 100.61s / 0 | 177.28s / 1 | 103.22s / 0 |
| `nursesched-sprint02_0_100` | 20.85s / 126 | 50.56s / 702 | 105.39s / 2312 | 52.28s / 702 |
| `lotsize_0_100` | TL / 96210 | 3.05s / 1505 | 3.05s / 1505 | 3.13s / 1505 |

THE CONTROL THAT MATTERS, because the obvious one is misleading:
`HBS_GREEDY=0` on the lb arm gives 142.23s / 15 nodes, which reads like a
search regression no heuristic change can touch. It is not. `HBS_GREEDY=0` on
the UB-ONLY arm gives 303.77s TIME LIMIT at a 32% gap / 36 nodes -- the ub-only
arm's 12s close is ENTIRELY greedy's candidate too. Against that control the
C1.d lb rule IMPROVES the search on this instance (303.77s TL -> 142.23s
optimal); what it cost was the heuristic. Never read a `HBS_GREEDY=0` number on
one arm as a statement about the other.

PADM needs no analogue -- its wholesale dual-bound copy
(`HBS_PADM_DUAL_BOUNDS`) already covers lb pins.

STILL NOT A STRICT IMPROVEMENT, even as a shift, and the reason is structural:
greedy's dual block is not only shipped as part of greedy's own candidate.
`polish_candidate` re-assembles EVERY candidate into a KKT vector and hands it
to `BilevelRounding::run`, whose sigma decode reads the DUAL entries to choose
a side per complementarity pair. So changing which optimal dual greedy returns
changes the point `round-polish` produces -- at an unchanged objective -- and
therefore changes the tree, on instances where greedy's own candidate is never
injected.

`nursesched-sprint02_0_100` is that case, and it also shows how little it
means. Its dual bound is 1089.5 = the optimum from the root LP, so the whole
tree is a hunt for a complementary point at that value and its length is close
to a lottery draw. Node counts for the SAME optimum, all deterministic:

| | ub only | \+ lb, nothing | \+ lb \+ release |
|---|---|---|---|
| default | 126 | 702 | 2312 |
| `HBS_GREEDY_DOMBOUND_RELEASE=0` | 126 | 378 | 378 |
| `HBS_GREEDY=0` | 2058 | 2812 | 2812 |

Turning greedy OFF on the ub-only arm costs 126 -> 2058 nodes by itself: a
bigger swing than anything C1.d's lb side or this change does. Read the
columns, not the rows -- and do not attribute a node-count change on this
instance to any of these knobs. The bottom two rows being identical across the
right-hand columns (`378`/`378`, `2812`/`2812`, to the node) is the check that
this change has exactly ONE channel: greedy's duals. Nothing else in it is
observable.

## Injection acceptance: the verdict, not the receipt (2026-08-26) (from kkt_heuristics.hpp, inject_best / heur_proves_optimal)

`setSolution` only RECORDS a point. The verdict -- `solutionFeasible`, then
`repairAtFixedPrimal` if only the dual block is wrong, then `addIncumbent` --
used to run in `HighsMipSolverData` AFTER the callback had returned, with no
signal back. Reading its `kOk` as "accepted" cost two things:

* `inject_best` stopped at the first candidate it offered. If that one was
  later discarded, the single injection was spent and every better candidate
  behind it was lost -- and the report table's `*` claimed it had been used.
* `heur_proves_optimal` short-circuited the remaining root heuristics on a
  candidate that merely REPORTED an objective at the root dual bound. On
  `biella1_0_100` the "(root bound attained: remaining root heuristics
  skipped)" line printed immediately before the rejection warning for that
  very point: PADM, the greedy sweep and the polish were abandoned for a
  point that was then thrown away.

Fix: `HighsCallbackInput::trySolution` -- the solver installs a certification
hook for the duration of a user-solution query, so the callback can put a
candidate to the REAL gate while it can still act on the answer. A rejected
point is disarmed and costs nothing; the next candidate still gets its turn.
The verdict covers certification (feasibility + dual re-derivation); the
incumbent gate still runs afterwards and may decline a certified point for
not improving, which no later candidate could fix anyway.

What the fix deliberately does NOT do is PREDICT the answer by checking the
candidate's bounds and rows here. That would discard exactly the candidates
`repairAtFixedPrimal` exists to rescue: a heuristic that solves the follower
on its own returns whichever dual basis its LP landed on, which need not
respect this model's dual-side pins, and is accepted after re-derivation.
The two gates that ARE applied up front -- integrality and the `lin_sd`
exactness check -- are primal, out of any repair's reach.

Measured (`HBS_DETERMINISTIC=1`, sequential, pinned binary + .so):

* `biella1_0_100`: baseline skipped padm/greedy-sweep/round-polish and starred
  a `greedy-root` point it then rejected. Now the rejection is seen first, the
  short-circuit does not fire, all five lanes run, and no lane is starred --
  because none was taken. Same optimum, same 489 nodes, 7.3 s -> 8.1 s (the
  cost of the work that used to be skipped for nothing).
* `tree-50_1-5-5_007` with `HBS_PADM_DUAL_BOUNDS=0` (a supported knob that
  restores the free-ranged 2nd block, so PADM's duals violate the model and
  the closure guard refuses the repair): baseline starred the rejected
  `padm-root` 30.0 and stopped. Now `padm-root` is rejected and `round-root`
  49.0 is offered and certified -- the second candidate gets the turn the
  burned slot used to deny it. Same optimum 24, same 547 nodes.
* Exposure is small by design: on the 434-instance baseline only
  `biella1_0_100` produces a user-solution rejection at all, the repair having
  absorbed the rest. This is graceful degradation for a bug class that has
  now bitten four times, not throughput.

## Greedy wall cap vs PADM runtime (from kkt_reformulation.hpp, heuristics_callback)

A greedy pass much longer than PADM rarely earns its wall-clock: on eil33, 114 s of greedy produced a point worse than PADM's. Hence the cap at a small multiple of PADM's runtime with cooperative cancel; greedy yields valid intermediate points (each hill-climbing move updates the best-so-far), so a cancel returns a less-refined feasible point, never junk.

## Root FJ disabled at j == 1 (from kkt_reformulation.hpp, heuristics_callback)

At a single thread FJ would run serially after PADM for its full budget and, on the dense KKT model, rarely beats PADM -- pure wall-clock waste. The time-gated node bursts (fj_run_node) cover the hard instances instead. At j >= 2 root FJ normally runs in its own parallel lane overlapping PADM for free.

## Option B restructured, 2026-07-16: fj-root IS the first burst (from kkt_reformulation.hpp, fj_padm_ladder)

The serial fj-root run is the first burst -- seeded at the best candidate with the cutoff armed and self-limiting via the stall exit. fj-root is a pre-B component, so a dry run leaves pre-B behavior bit-for-bit. The former standalone first burst taxed every easy instance ~0.5 s of dry runs (+18% sgm total time), and its nothing-to-gain dual-bound gate proved vacuous -- the root bound is still unlifted when heuristics fire. Only an fj-root HIT, which proves the basin has more to give, buys the coupling ladder: PADM re-solves warm from the FJ point under the tighter objective cut (with the B+ per-pair penalty weights from FJ's bump profile), a further burst hunts from the improved basin, and the loop repeats until either side comes back dry.

## Ladder burst budget fraction (from kkt_reformulation.hpp, fj_padm_ladder)

Cumulative burst wall must stay under a small fraction of the remaining B&B time so ladder bursts only run where they are effectively free: replicates at TL 45 showed root gains did not survive the tree search losing 7-25% of its time.

## Root PADM opens LOW; scale-aware is the fallback (2026-08-09) (from kkt_reformulation.hpp, padm_run_root)

The scale-aware penalty (several doublings above the standalone start, balanced against the objective scales) buys fast feasibility -- it crushes the complementarity products immediately -- at the cost of freezing the first basin the warm seed sits in. Measured 2026-08-09 (root-only probes, 95 mixed-integer + 45 interdiction-family instances): opening LOW instead reaches far better basins on interdiction-type models (rndgraph root gaps 411% -> 0.7%, 1338% -> 13.5%) and is neutral-to-better on 93/95 mixed-integer instances; its one failure mode is a cheap, detectable stall. So the root run opens at the standalone value 1 and keeps the scale-aware value as the fallback; a user -Q value pins both. Node runs keep the scale-aware start (node LP re-seeds are genuinely near-complementary, where the low-penalty ramp would only stall); ladder re-solves use the penalty that actually opened the root run.

## Portfolio worker diversification: collision history (from kkt_reformulation.hpp, padm_run_root)

The fourth portfolio slot used to run a box trust region, dropped with the localization feature (188-instance A/B: no wins, several losses). Replacing it with a plain seed flip made worker 3 byte-identical to worker 1 -- same seed side, same ipm, and both odd so the same penalty -- silently costing a core; the bit decomposition (three independent binary axes, one per bit of the worker index) removes that whole class of collision. Axes TOGGLE rather than assign so the workers stay distinct when the user has already flipped a default (HBS_PADM_IPM=1 previously collapsed worker 2 onto worker 0).

## Low-open stall rescue: measurements (from kkt_reformulation.hpp, padm_run_root)

At the low opening penalty the warm-seeded iterate can fail to move at all; the stall escalation then jumps to the max penalty and gives up after ~10 iterations without a point (measured: xuLarge1000-2/-10; MAX_PENALTY_PARAM_REACHED is the measured signature, but any no-incumbent exit gets the retry). The failed attempt poisons the persistent instance: re-solving on it at the scale-aware penalty reproduces the stall (warm simplex) or hits numerical trouble (barrier, or after clearSolver) -- all measured -- so the problem is rebuilt outright. The rescue gets the FULL original cap: rebuild + first cold MIP solve already exceed typical leftovers on the largest instances (measured: half-cap rescues finished 0 iterations). Only stall instances pay the overrun (~1.5x cap total), clamped against the remaining B&B budget.

## Node-PADM localization removed 2026-08-10 (from kkt_reformulation.hpp, padm_run_node)

The node-pattern localization that used to fix the node point's complementarity pattern was removed 2026-08-10 after a 188-instance A/B measured it byte-identical to plain. With it went the never-recover policy and the catch-block unrestrict, so nothing a node run does can leave the shared persistent instance restricted -- the invariant retained in the code comment.

## Node-heuristic dry-streak latch and combined pool (from kkt_reformulation.hpp, node_heur_* members)

On most instances the node heuristics never improve the incumbent (repo measurement: +1 solve in a 59-instance family) yet each kept burning its 5%-of-TL wall pool, adding several seconds of pure overhead (historically mis-charged to "root heuristics") -- hence the latch after a configurable number of consecutive dry Dive passes. The combined pool: on interKP the node PADM finds the optimal incumbent in its first ~1 ms run, so a small shared pool keeps that early win while capping the dry-run tax.
