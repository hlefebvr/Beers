# Beers LP design

The node-LP engine, Beers LP (`beers/lp/`, namespace `beers::lp`), is a sparse
dual simplex that keeps its state between the solves of a pair tree. This
file states its design and contracts. It is condensed from the engine's
working specifications (sparse linear algebra and dual simplex kernel,
structure-aware node driver, refactorization policy). This file is the one
place for the engine's contract; the adapter that drives it, the reasons for
each design choice with the numbers that decided it, the report lines and
the tests are in [beers_lp.md](beers_lp.md); rejected alternatives in
[measured_negatives.md](measured_negatives.md); the knobs in
[solver_options.md](solver_options.md). Section numbers are cited from the
code as "beers_lp_design.md section N".

The engine has no dependency on any other LP solver: it reads and writes
only the neutral types of `beers/lp/LpTypes.h` (`LpModel`, `LpBasis`). The
adapter that owns it decides which solves reach it. A solve no route takes
goes to the solver object's own solve, whose simplex is this engine under
the default `bilevel_simplex_solver=beers-lp` and the built-in simplex
under `bilevel_simplex_solver=highs` (which builds no routes, so no solve
reaches the engine). A solve that a route declines comes back unanswered
(status unknown, no solution: `BeersLpRoutes::answerDeclined`), and so does
a solve that the engine declines inside the object's own solve
(`BeersSimplex`); no other solver re-solves either.

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> runs of it recorded in this file predate the switch; to repeat one, set it.

## 1. Result contract

A solve returns one of:

- **Optimal**: primal and dual feasible within tolP / tolD in original
  units, verified (section 9.1) before it is returned.
- **Infeasible**: with a Farkas ray, by the native solver's absolute rule
  on node LPs and by the tolP-relaxed test on the λ-cleanup lane
  (section 9.2); a claim of primal phase 1 always by the tolP-relaxed
  test (section 7.1).
- **Unbounded** (primal phase 2 only): with a ray whose cost and row
  activities are certified by exact signs, or, after the recovery chain,
  whose row residues are within the rounding bound of their rows
  (section 9.3).
- **Cutoff**: the Lagrangian bound L(y) of the current duals exceeds the
  cutoff (section 9.4).
- **IterationLimit / TimeLimit / Interrupted**: the current basis, as a
  valid basis, with the bound L(y) where one is known. IterationLimit
  comes from the request's limit or from the engine's own cap of
  50 (n + m) + 10000 iterations per solve (dual loop) or per primal
  phase-2 run; the cap is marked `Result::internalCap`. A request may also
  carry a work limit (`Request::workLimit`, in the units of the factor's
  iteration work, section 4): the solve stops as at an iteration limit at
  the first iteration that starts with that much work spent since the solve
  began, marked `Result::workStop`. The stop reads no clock, so it is
  deterministic, and it overruns by at most one iteration's work. The
  dual loop, the primal clean-up and both primal phases test it where they
  test the iteration limit; a recovery restart (section 7.2) keeps the stop
  of the solve's first attempt. Interrupted
  comes from the request's interrupt flag, read every 16 iterations
  together with the clock of the time limit, so one stop overruns by at
  most 16 iterations and the exit's L(y) pass.
- **Unreliable(reason)**: no claim. The adapter re-solves natively, warm
  from the engine's basis; the engine's state is dropped. The reasons are
  `Decline` (accuracy, stall, unproven infeasibility, unverified
  Unbounded, bad edit, ...). On the node route the engine restarts by
  itself before it returns one (section 7.2).

The engine never returns an unverified Infeasible, Unbounded or Cutoff.

## 2. LP form, scaling and tolerances

Variables j = 0..n-1 are structural, j = n+i is the logical of row i:
A x - s = 0 with bounds on x and on the row activities s. The logical
column of row i is -e_i, so its reduced cost is the row dual,
d_{n+i} = y_i, and y is never stored separately. The objective is
min c^T x + offset. A maximize model is loaded with its costs and offset
negated (`LpData`) and solved as that minimisation; the public boundary of
`DualSimplex` works in the model's sense:

| quantity | direction | where the sign is handled |
|---|---|---|
| costs, offset | in, at load | `LpData::load` |
| cost edits (`Edits::costs`, `Edits::colCost`) | in | `DualSimplex::minEdits` |
| `Request::cutoff` (met when the upper bound falls below it; `kLpInf` = none) | in | `DualSimplex::minRequest` |
| `Result::objective`, `Result::dualBound` | out | `DualSimplex::callerResult` |
| `objective()`, `dualBound()`, `colCost(j)` | out | the accessors (`toCaller`) |
| row duals, reduced costs (live, bound duals, any state) | out | `colDual`, `rowDual`, `exportColDual(s)`, `exportRowDual(s)` |
| values, basis, Farkas ray, primal ray, infeasibility measures, tableau queries | out | none: they carry no sign of the sense |

The internal state, checkpoints and `freshReducedCostRatio` stay in the
minimisation sense.

`LpData` holds the immutable column- and row-wise copies of A, costs and
bounds, scaled by powers of two (exact): two to four equilibration passes
of row then column factors, clamped to [2^-30, 2^30]. A block of dense
rows (more than max(dense x n, minNz) entries, at least a few rows, at most
a small share of the rows) is left out of the passes and gets its exponent
from its largest entry afterwards; appended rows follow the same rule
under the kept column scaling. The data sit in an immutable table behind
the `LpData` handle, and a second engine can be loaded on the table of an
engine that loaded the same model (`DualSimplex::load(const LpData&,
colLower, colUpper)`): it shares the table instead of scaling and copying
the matrix again, and sets up everything else as a load of the model does
(the count of free columns from the bounds passed in; the first solve then
passes the current bounds in full). The engines may run on different
threads: they only read the table. Tolerances are per variable
(tolP_j = tolP / scale_j, tolD_j = tolD x scale_j), so every check
corresponds to the same absolute tolerance in original units, and every
export (values, duals, objective, ray, basis) is in original units.

The primal tolerance of a loaded LP can change in place
(`setPrimalTolerance`). Factor, basis, values, duals and weights stay.
What was derived from the old tolerance is rebuilt: tolP_j, the
infeasibility set of the current state (every basic value against the new
tolerance) and the verification base, so the next Optimal claim runs the
full pass. A tighter tolerance thus turns basics that were inside the old
one into leaving candidates of the next solve; with none the solve answers
without a pivot. A checkpoint records which tolerance its infeasibility set
was built under (an index into the LP's list of tolerances, in padding of
`Checkpoint`, whose size the kept-state budget counts) and rebuilds the set
when it is activated under another one. The dual tolerance has no such
path: the adapter reloads the workspace when it changes.

## 3. Basis representation and the minor LU

At each refactor the epoch freezes head0. Rows split into R1 (logical
nonbasic) and R2 (logical basic), basics into S (structurals, k of them)
and L (logicals). After permutation

    B0 = [ A11   0 ]     A11 = A[R1, S]  (k x k, factored)
         [ A21  -I ]     A21 = A[R2, S]

so FTRAN is A11 x_S = b1, x_L = A21 x_S - b2, and BTRAN is y2 = -c_L,
A11^T y1 = c_S + A21^T c_L. Only the minor A11 is factored
(`MinorFactor`): singleton pre-elimination, then Markowitz with threshold
u = 0.1 (raised after an accuracy failure) and a short search, and a dense
partial-pivoting tail when the active block passes 35 % density. A
singular minor is repaired by replacing each dependent structural with the
logical of a dependent row; the driver is told (`repaired`). A21 is copied
compactly per epoch.

## 4. Triangular solves and sparse vectors

`IndexedVector` keeps values and the index of their nonzeros while the
count stays below a fill limit; past it the vector is dense and loops scan.
No kernel clears a full indexed vector. The minor's L and U are stored
twice (by row and by column) so every solve runs in push form; each solve
class (column, row, tau, flips) chooses per pass between a dense loop and a
hyper-sparse path (DFS reach and topological order) by an exponentially
weighted density prediction with hysteresis (`SolvePathModel`). Results
are the same in either path up to operation order; the choice depends only
on deterministic counts.

Every solve also books deterministic work per class (factor line entries
reached, etas in the file, live eta entries, result entries;
`BasisFactor::solveWork`). `iterationWork()` sums the column, tau and row
classes in native-tick units; it is the figure the adapter charges to the
effort clock (`beers_lp.md`, section 4.8). Flip solves, the `kOther`
class (fresh primal / dual values, weight checks, shift removal, cost
edits, tableau queries) and solves inside a `WorkPause` (basis installs)
are counted but not part of it. The tick-clock follow-up (2026-11-15)
measured what charging them would
do on the λ-cleanup lane (10 cells): flips and `kOther` add 0.17-0.36 of
the charge in units (0.83 on nursesched-medium, plus 0.72 in installs) and
take 6-14 % of the lane's wall (33 % with installs on nursesched-medium),
while the charged classes take 20-41 % and the uncounted rest (PRICE,
ratio test, updates, edit application) 35-59 %; charged with
`kBeersLpTickScale` they would move the lane from 1.03x to 0.81x native's
ticks per wall second (geomean over 10 cells), so they stay uncharged.

## 5. Updates, epochs and refactors

An epoch is one factorization of B0 plus its updates. Three update
representations exist, chosen per epoch:

- **full PFI**: product-form etas over all positions, append-only;
- **compact PFI**: etas over the structurals only; logical components are
  recomputed as x_{L,i} = a_i^T x_S - b_i, which holds for every
  intermediate basis, so large-m LPs whose etas would be mostly logical
  entries store a fraction of them;
- **Forrest-Tomlin on the minor**: append-only spikes and row etas, used
  when it stores less than the PFI form would; the choice is sampled on
  a shadow while an epoch runs (auto mode).

The auto rule requests compact epochs (basic columns holding at least 60 %
of their entries on basic-slack rows) only on engines without the exact-DSE
tau FTRAN; engines with it take full PFI epochs. Forrest-Tomlin replaces
either when the moving averages of its storage ratio and eta share pass
their enter thresholds (8 and 0.10; leave below 4 or 0.05; decided after
16 updates and 16 shadow samples), or, before the first decision, when
k >= 15000.

Every update slot carries a serial; `mark()` records (epoch, t, serial of
slot t). `restore(mark)` is valid iff the epoch is the mark's and slot t
still has that serial, and then truncates in O(t): slots 1..t are byte
identical, so solves after a restore are bitwise those at mark time. An
older epoch held by a mark is made current by a pointer swap.

Refactor triggers: the update cap (64 updates), eta work beyond a multiple
of the factor's own work, the row-index pool, an accuracy failure, a
rejected update pivot, and the activation of a deferred row. On large bases
a Forrest-Tomlin or full-PFI epoch may run past the cap while a cost rule
says its update overhead has not yet paid a rebuild: kappa (t S_t - P_t)
>= R, with S_t the stored eta entries, P_t their prefix sum, kappa the
measured hit factor and R the epoch's build cost, all deterministic work
counters. Below that build size, an epoch whose build B is at least
2.5e5 units runs on while kappa (t S_t - P_t) < min(1, (t / 64)^2 / 16) B,
up to 256 updates (`BasisFactor::extendPastCap`). Past the cap fresh values
still run every 64 iterations, and a checkpoint carries its own count of
iterations since fresh values (`Checkpoint::sinceFresh`) so a restore does
not force them. Released epochs return to a per-factor pool of 8 and the
next build reuses one. Drift measured at a refactor is never a trigger; it
only asks for fresh values (section 9.1).

## 6. The dual simplex iteration

One iteration: CHUZR over the incremental infeasibility list (largest
infeasibility^2 / DSE weight), BTRAN of e_r with an exact weight for the
chosen row, PRICE of the pivot row (row-wise over a partition of the
eligible columns when rho is sparse, column-wise otherwise, and an
ascending row-wise pass in the dense regime when it is cheaper; all forms
give the same values), the ratio test, FTRAN of the entering column,
the DSE FTRAN of rho, the flip FTRAN, then the dual, primal and weight
updates and the eta append.

The ratio test (`RatioTest`) is Harris two-pass with bound flipping: groups
of candidates are passed while the dual slope stays positive and flipped
to their other bound; within the last group the largest |alpha| wins, with
a seeded tie-break. The Harris tolerance ramps from 0.5 to 0.99 tolD over
the first 100 updates after a refactor. A pivot below the acceptance
threshold rejects the row for the solve.

After a shift removal of the solve left dual infeasibility, the ratio test
is the textbook one for the rest of the solve (Harris tolerance 1e-6 tolD,
`kHarrisAfterFailedRemoval`). With the slack the loop can repeat itself:
Harris steps leave wrong signs within tolD, shifts repair them, their
removal leaves the same dual infeasibility, the primal clean-up returns at
the first primal infeasibility, and the dual loop makes the same pivots
and shifts again until the three removal rounds are used up (measured on
general20-20-10-20-20-4 under `-r mip-lp`: bit-equal pivots in every
round, 115 pivots per declined attempt on a 103-row LP). The smallest-ratio
step turns no reduced cost wrong-signed. Replays of 498 dumped LPs of that
instance that declined for this reason: 427 still declined before, 247
with the standalone step of the recovery chain (section 7.2), 50 with this
rule as well; every answer has the native solver's status and objective.

DSE weights are exact at a cold install (blocked BTRANs) and carried by
variable across restores; on the cleanup lane an approximate update
without the tau FTRAN is used on warm solves, until a solve turns out long
(`Request::exactWeightsAfter`: exact weights are seeded at the current
basis and the exact update finishes the solve; the lane's cold solves run
it from the start). A cold solve (standalone, or from the slack
basis) whose tau FTRAN results run dense while the iteration's other
vectors stay sparse (running averages: tau density above 1 % and above
sqrt(1000) times the largest of alphaCol, rho and the pivotal row; such
iterations at least 5 % of the solve, past 0.1 (n + m) iterations)
switches to the approximate update for the rest of the solve, from unit
weights; a solve under `Request::exactWeightsAfter` (the cleanup lane)
keeps the exact update. There the tau FTRAN was most of the solve (73 % and 54 % on two
measured heuristic LPs). Warm solves keep the exact update.

**Standalone solves** (`Config::standalone`: the configuration of a solve
that must end with an answer, as for a cold LP solved to the end; the node
route and the cleanup lane leave it off and run it as the recovery chain's
last step) keep the iterate dual feasible and recover where
the engine would otherwise decline:

- The Harris tolerance stays at 0.5 tolD for the whole solve instead of
  ramping from 0.5 to 0.99 tolD after each refactor. A group member the
  step turns wrong-signed then stays within the tolerance that later
  ratio tests relax by, so it never returns with a negative relaxed ratio
  that clamps the step to zero; with the ramp, the wrong signs made at
  0.99 tolD do after the next refactor. They are left for the exit
  cleanup, as in the node configuration (cost-shifting each of them at
  once cost millions of shifts on degenerate LPs).
- Candidates below the pivot threshold that end the step (a free
  nonbasic with a noise reduced cost and |alpha| between the candidate
  and the pivot tolerance pins the Harris bound just below zero) are
  passed without a flip (`RatioTest::Input::passSmall`) and cost-shifted
  when the step leaves them wrong-signed; a row is rejected only when
  every candidate is below the threshold.
- A rejected row after basis updates is retried from a fresh factor;
  rejections do not decline by count; when only rejected rows are left
  infeasible, the marks are cleared and the rows retried from a fresh
  factor, once per pivot made since the last clear, before the solve
  declines.

The eligible partition (`EligibleRows`) keeps, per row, the entries of
nonbasic non-fixed columns first; entering and leaving columns move in
O(column length).

## 7. Degeneracy, shifts and their removal

- **Entry perturbation** (Koberstein 2005, section 6.3.1): on warm solves
  that enter with primal infeasibility, and on a cold entry from a basis
  when the request asks for it (`Request::perturbColdEntry`; the node
  adapter asks for it on root requests, slack starts and the first start
  after a decline), zero-cost structurals get a random cost shift of
  bounded magnitude, with the sign of their finite lower bound; not on large LPs (`BEERS_LP_PERTURB_MAX_ROWS`) and not on
  LPs with many free structurals (the free-column rule). Wrong signs the
  perturbation creates are repaired by cost shifts only, never by
  flipping a boxed column across its range; those shifts land at a small
  random margin on the feasible side instead of exactly 0.
- **Tie ladder**: after a few zero dual steps, tied ratio-test candidates
  get small cost shifts; it is skipped while a free column pins the step
  (the pinned gate) and on solves whose perturbation already moved enough
  rows. The free-column rule that drops the entry perturbation drops the
  ladder too, except in a standalone solve, which would otherwise run
  wholly unperturbed.
- **Stall**: a window without objective progress triggers a bounded local
  perturbation, then Unreliable. A solve that keeps making progress ends
  at the engine's iteration cap (section 1) instead. A standalone solve
  (section 6) perturbs at every stall window and never declines for a
  stall: on a degenerate optimal face the dual objective is constant and
  the primal infeasibility sum is not monotone, so the progress test fails
  on solves that do converge; the iteration cap bounds them.
- **Standalone entry perturbation**: a standalone solve takes the entry
  perturbation on its cold entry, at every size and on every structural
  (costed columns too, as the recipe specifies), except, on LPs with at
  least `Config::perturbMaxRows` rows, the structurals with a single
  entry. Below that size they are perturbed too: in a KKT model they are
  multipliers, and unperturbed they keep the mass the pivot order gave
  them (bmilplib root LPs: 12 to 20 % more multiplier mass and a quarter
  fewer violated pairs than the standard solver's vertex; perturbed, both
  are in its range). A structural with a single entry is a scaled logical of
  its row; on the large LPs it stays unperturbed, as the logicals do. Left at d_j = 0, the
  zero-cost ones enter on degenerate pivots that clear their own row and
  leave B^-1 a_q a unit vector, a cheap crash from the slack basis on LPs
  with many of them; perturbed, the ratio test picks among them by the
  random magnitudes, and the bases built that way give dense FTRAN results
  (up to 96 % of m on the measured LPs) for the rest of the solve. The
  free-column rule still applies.
- **Shifts** (a cost shift c_j += -d_j recorded in a list) repair
  wrong-signed reduced costs at install, after releases and in the ratio
  test. At optimality every shift is removed and d recomputed; a dual
  infeasibility that appears is cleaned by primal iterations (primal phase
  2 in solves with cost edits, a Dantzig cleanup otherwise). After the
  round limits the solve finishes in primal phase 2 over every candidate
  (the primal finish). A finish that ends primal infeasible (the removal of
  its bound perturbation leaves basics beyond their bounds) returns to the
  dual loop from its dual feasible basis, and the next failed removal
  finishes in primal phase 2 again, up to ten finishes per solve; from the
  first finish on the tie ladder is off, since its shifts are what the next
  removal leaves wrong-signed. Only then does the solve end Unreliable.
  Measured on 16 declined cleanup LPs of drayage-25-23 (5545 rows,
  feastol-widened equality rows, the lane's tolP 1e-9; lane configuration
  without the recovery chain): one finish answers 6, three 10, ten 12, a
  hundred no more; with the recovery chain (node configuration) 15; every
  answer at the standard solver's objective within 1e-10.

## 7.1 Primal simplex from any basis (primal phase 1)

`Method::kPrimal` runs the primal simplex from any state the engine can
factor: a cold start installs the given basis or the slack basis without
the dual repair, a warm start takes the edited state. Primal feasible:
primal phase 2 when dual infeasible, then the dual loop's Optimal exit (as
for every primal entry). Primal infeasible: primal phase 1
(`PrimalPhase1.cpp`), then the same.

- **Objective**: the sum of the basics' bound violations beyond tolP in
  the scaled space, with the composite costs -1 / 0 / +1 per basic
  (no artificial variables, no big-M). Its duals y1 = B^-T c1_B and
  reduced costs d1 are recomputed (BTRAN + PRICE) whenever a basic's
  composite cost changes, else updated by the pivot row. Pricing: Devex
  on d1, with the tolerance tol_.dual in phase-1 units (tolD_v would
  scale with the variable).
- **Ratio test** (piecewise linear): violating basics moving towards
  their violated bound are breakpoints where the phase-1 slope grows by
  their rate; feasible basics (and violating ones once feasible) block at
  the bound they move to (Harris with tolP), as does the range of the
  entering column (flip). The step is the first breakpoint where the slope
  turns non-negative (the minimiser along the ray) if it precedes every
  block, else the block. Violations never increase; the leaving variable
  leaves at the bound it reached.
- **Degeneracy**: phase 2's lazy bound perturbation of degenerate feasible
  blockers; removed before the run ends (a violation it hid continues the
  run unperturbed).
- **Infeasible**: at a phase-1 optimum with violations left (fresh factor,
  no perturbation) y1 is a Farkas ray: z = y1^T [A, -I] equals c1 on the
  basics and has the allowed sign on the nonbasics, so the box maximum of
  z^T (x, s) is minus the violation sum. It is refined and certified by
  the dual loop's check (`farkasCheck`, the infeasible basic logicals'
  entries kept) with the tolP relaxation; a ray failing it declines
  (Unreliable, unproven infeasibility).
- **Limits** inside phase 1 (iteration, engine cap, time, interrupt) end
  with a valid basis whose reduced costs are recomputed and repaired as
  for the dual loop (flip boxed, shift the rest), so either method
  continues from it.
- `Method::kPrimalIfFeasible` keeps the earlier entry: phase 2 from a
  primal feasible state, the dual path otherwise (the λ-cleanup lane's
  cold primal start uses it).

## 7.2 Recovery before a decline

With `Config::recoverDeclines` (set by the node route for every workspace
it builds: pair trees, probe copies, root re-solves, integer trees, and by
the cleanup lane for its engine; off for standalone solves) a solve that would end
Unreliable restarts by itself first (`DualSimplex::recover`). A declined
attempt leaves a basis and the LP's current bounds and costs. What it
cannot continue from is its own bookkeeping: cost shifts whose removal
leaves wrong signs, rows marked rejected, the perturbation of a warm entry.
Each step installs a basis afresh (refactor at the ordinary Markowitz
threshold, x_B and d recomputed from the unshifted costs, exact weights on
small LPs; no entry perturbation in the first two) and runs the dual loop
again on the iterations and the time the request has left:

1. **Reached basis** (`Recovery::kFreshBasis`): the basis of the declined
   attempt, usually a few pivots from the end.
2. **Entry basis** (`Recovery::kEntryBasis`): the basis the solve started
   from, the last Optimal state of this LP that the caller restored or
   continued. A warm solve only; a cold solve was installed afresh from
   its start basis already. The statuses are copied at the entry of every
   warm solve (n + m bytes).
3. **Standalone solve** (`Recovery::kStandalone`): the start basis once
   more (the entry basis of a warm solve, the given basis of a cold one),
   solved as `Config::standalone` with the entry perturbation, whatever
   the workspace's perturbation setting and the LP's size. The dual loop
   then recovers where the node configuration declines early: a rejected
   row is retried from a fresh factor, the rejected rows are cleared after
   pivots, a second stall perturbs again, the Harris tolerance is
   constant.
   The workspace's infeasibility rule and tolerances stay, and its
   configuration is restored after the step.
   In this step only (`DualSimplex::lastResort_`) the engine takes four
   last resorts where every earlier attempt declined:
   - **A pivot below the pivot threshold.** A leaving row whose ratio-test
     candidates are all below the pivot threshold (1e-7) is pivoted, from a
     fresh factor, on its largest candidate down to the update tolerance
     (1e-9); the row and column values of that pivot must agree to 1e-7
     relative (the ordinary check is absolute and would pass any two
     values of that size); a pivot the factor does not resolve to that
     agreement rejects the row as the ratio test would have, without an
     accuracy failure (three of those declined satellites1-25_50_50 node
     LPs for accuracy). The native dual simplex accepts candidates down
     to 1e-9 at a fresh factor as well. Measured on general30-20-20-20-20-6
     `-r mip-lp`: the leaving row's only candidate was a free difference
     column reached through cut rows with coefficients near 1e-6, |alpha|
     = 2e-8; the declined node LPs end Infeasible two pivots later, as the
     native solver's (replay of 47 dumped declines: 25 of them declined in
     every step from the dumped basis, all 47 are answered).
     The step's ratio test passes candidates below the threshold
     (`Input::passSmall`) and goes on flipping. A passed candidate with an
     infinite range is never flipped, so when the flips take every other
     candidate the row ends without one although it has one, and its ray
     leans on that infinite side and proves nothing: such a row takes the
     same small pivot, from a fresh factor only. A row whose passed
     candidates are all boxed ends without a candidate as before.
   - **The unproven rows met again from a fresh factor.** A row without a
     ratio-test candidate whose ray passes the absolute rule's tests except
     freshness (section 4.7 of [beers_lp.md](beers_lp.md)) is retried from
     a refactor, but CHUZR then picks other rows first, so the row comes
     back after a few pivots and is never met fresh; after eight such rows
     the solve declined. Before that decline (and before the Optimal exit's
     decline with only unproven rows left) the rejected rows are queued
     once and CHUZR takes them first after a refactor, each while it is
     still beyond its bound: claimed, pivoted or rejected again.
     cmflsp50-24-8-8_0_100 `-r mip-lp` (11166 rows): gaps of 64 to 560
     against tolerances of 1e-6 to 4e-6, rounding bounds below 4e-7, every
     row met 2 to 5 updates after its refactor; with the recheck all 18
     dumped declines end Infeasible (the native solver: Infeasible on 6,
     Unknown on 12).
   - **The absolute rule's guarantee as the claim.** The absolute rule
     claims with (2) gap > t and (3) errM <= 1e-6 gap, two sufficient
     conditions for -M* >= gap - errM >= (1 - 1e-6) t (section 4.7 of
     [beers_lp.md](beers_lp.md)). The step claims with that inequality
     itself: (2) fails on a gap equal to t up to rounding, which the row
     selection calls violated (plusBCPIns_8_7_9, general20-30-10-20-20-1
     `-r mip-lp`: x = 2 + 2e-6 against the bound 2, x = 8 + 8.97e-6 against
     8), and (3) on a gap far above t whose rounding bound exceeds the share
     (satellites1-25_50_50: gap 3.75, errM 2.9e-5, tolerance 1e-6). Each LP
     is infeasible in exact arithmetic; the native solver claims them.
   - **Primal ratio-test entries below the pivot tolerance do not block**
     (the primal cleanup after a shift removal, primal phase 2). An
     entering column blocked only by such a row ended the cleanup (|alpha|
     < 1e-7, code 1) and the solve declined for dual infeasibility after the
     shift removal. Passed over, the row ends beyond its bound by the step
     times its tiny rate, the cleanup returns to the dual loop (code 2),
     which pivots it out. general30-30-30-20-20-3 `-r mip-lp`: the entering
     column was blocked by a row with |alpha| = 3.3e-8 at a primal slack of
     2.7e-5; the two reproducing dumps end Optimal at the native solver's
     objective. Taking the small pivot instead (as in the dual loop) also
     answered them, but on dumped cleanup-lane LPs replayed in the node
     configuration it reached a verified Optimal 4e-4 below the native
     optimum: the passed-over row is the safer rule.
   Every one of them acts only in a solve that the two basis restarts left
   Unreliable, so a run whose solves never reach the step is unchanged.
4. **A pivot small only in the scaled LP** (after step 3; its result
   reports step 3: `Result::recovery` `kStandalone`, counted in
   `recoveryAnswered` under step 3 when it answers, not again in
   `recoveryTried`; its own counters `Counters::smallPivotStarts`,
   `smallPivotAnswered`, `smallPivotTightened`, `Result::smallPivotRestart`,
   and in the LP routes report the `recovery:` line's "through a pivot
   small only in the scaled LP (n answered)"). The candidate tolerance
   (1e-9) is absolute in the scaled LP, where the tableau entry is
   alpha'_pj = alpha_pj scale_j / scale_p, and the factor's absolute pivot
   tolerance is 1e-11 max(1, max|A11|) for the whole basis minor. The
   scaling balances rows and columns as a whole and can leave both far
   below the LP's own magnitudes.
   - *Record.* The first leaving row of step 3 without a candidate from a
     fresh factor (before any rule decides it) records, of the nonbasic
     columns that would move it towards its bound along an unbounded
     side, the one with the largest |alpha_pj| in original units if that
     passes the ratio test's pivot acceptance there (1e-7), with the basis
     that pivots it in for the leaving variable
     (`DualSimplex::noteSmallPivotStart`). The bar only keeps the restart
     from running where it cannot help (enigma-0.500000 seed 4 of
     `beers/check/lp_dumps` has its entry between 1e-9 and 1e-7 and records
     none; a test pins it); it is not what keeps the restart's answers
     sound (below), and original units are the user's.
   - *Attempt.* When step 3 ends Unreliable, that basis is installed
     afresh and solved as step 3 is (standalone, entry perturbation, the
     step's last-resort rules), except that it records no restart basis
     and no tolerance candidate, with column floors in the factor: each
     column's absolute pivot tolerance is 1e-11 max(1, its largest entry)
     (`BasisFactor::setColumnPivotFloor`). Not run when step 3's pending
     claim is the absolute rule's exact proof (no unbounded mass, no entry
     ignored by its rounding bound): nothing may replace that.
   - *Against a pending tolerance claim.* Without a claim the attempt's
     answer stands as any step's. With one, only a proof that the LP is
     feasible at tolP replaces it (`DualSimplex::smallPivotRefutes`): an
     Optimal point that satisfies every bound and every row within tolP
     in exact arithmetic (row activities summed exactly over the doubles
     a_ij and x_j, `ExactSum`). The engine's own acceptance of an Optimal
     point (tolP plus each row's rounding bound at the point) is not such
     a proof: on terms of 5e15 it allows about 40. The point the attempt
     reaches is itself beyond the claim's radius (the claim's identity
     forces every point of the LP there) and its tight rows hold only up
     to the rounding of their terms, so when it fails the exact test the
     LP is solved once more from that vertex with every finite row side
     moved inwards by the row's rounding bound at the point, d_i = 2
     (nnz_i + 1) u sum_j |a_ij x_j| (equality rows and rows narrower than
     2 d_i keep their sides), and that point is tested against the LP's
     own sides; a third solve restores the sides from the basis it reached
     and answers. Otherwise the claim answers as without the attempt, from
     the basis step 3 reached.
   - *Measured.* The LP of issue #223 (4 columns, 5 rows, entries 1 to
     1e13, every feasible point has x1 >= 1e6): x1 is scaled by 2^-6, its
     row by 2^-26, so its entry 1.0 is 2.3e-10 scaled; x0 and x1 are
     near-dependent in three rows and every feasible basis holds both, so
     x1's pivot left after x0's is 1.6e-10 against a minor tolerance of
     2.4e-8 and the factor declared it dependent. Step 3 declined and the
     tolerance claim answered Infeasible (beers_lp.md 4.7). The attempt
     reaches the vertex at once; it violates row 3 by 4.1e-4 in exact
     arithmetic (terms of 3e12; ulp(1e6) times 3e6 is 3.5e-4), so the
     exact test refuses it, and the point with rows tightened by their
     rounding bounds passes: answered Optimal, presolve off and on.
     neos-3754480-nidda_0_100 (lp-lp, 50000 nodes) with the bar lowered to
     1e-9: 125 restarts, none answered, every claim stands (before the
     guard, 48 of them answered Optimal at points with row residuals of
     1e-4 to 0.3 on terms of 1e13 to 5e15, and the tree lost 305 more
     solves to declines). The restarts that do not answer still move the
     tree there (LP iterations 785228 against 791537): they advance the
     iteration count that seeds the ratio test's tie-break. With the 1e-7
     bar it restarts 12 node LPs, none answers, and its nodes and LP
     iterations are develop's.
   - *The factor.* A column floor of 1e-11 max(1, own entries) ignores
     cancellation against the multipliers of larger columns: a leftover
     pivot of 1e-10 may be rounding noise of entries of 1e8. The build has
     no residual check of its own. What catches such a factor is what
     catches any: the per-pivot agreement of the row and column alpha
     (1e-7), the accuracy failures after it, the verification of an
     Optimal exit from A x, and, against a pending claim, the exact test
     above.

After the last step (with `Config::toleranceClaim`, on by default; the
λ-cleanup lane clears it at its own primal tolerance): a solve no step
answered whose standalone step met a leaving row with no ratio-test
candidate from a fresh factor, refused by every exact rule, whose
multiplier vector passes the tolerance test (unbounded entries summed into
a mass mu <= 1e-9 instead of voiding the vector, gap - errM >= (1 - 1e-6)
t, radius (gap - errM) / mu >= t / 2^-53; [beers_lp.md 4.7](beers_lp.md#47-the-infeasibility-rule);
a vector the test refuses after the relative drop of small multipliers on
rows with a finite side is tested once more with them kept, since the drop
moves z off zero on the free basic columns of those rows; when that fails
too, rows of B^-1 whose basic variables pair with a finite bound are added
to move the mass off the nonbasic columns, and each result is tested the
same way)
is answered Infeasible with that ray (`Result::proof` `tolerance`, or
`exact` when mu = 0 and no infinite-side entry was ignored by its rounding
bound without being exactly zero; beers_lp.md 4.7), from the step's
reached basis installed afresh. The
ray does not depend on the basis, so the row met first and the row
claimed may be pivots apart; the claim waits for the whole chain, so a row
the step pivots or resolves later never reaches it.

A step that ends with any status but Unreliable answers the solve;
`Result::recovery` names it, `Result::recoveredFrom` the first attempt's
reason, and `Result::iterations` counts every attempt. A step that declines
leaves the next one, and after the last one the caller (which returns the
request unanswered), the basis it reached; the solve then ends Unreliable with the first reason.
`Counters::recoveryTried` / `recoveryAnswered` count by step and reason.
The restarts' iterations go through the same work counter as every other
iteration; like every basis install, their refactor and weight seeding are
not iteration work.

Steps 1 and 2 take three reasons: a rejected pivot, dual infeasibility
after the shift removal, and a stall. Step 3 takes every reason of a loaded
LP (accuracy, drift, unproven infeasibility and no factor as well): it is
another path through the LP, not the declined one again. The integer-tree
workspaces run unperturbed, and their declined LPs are the ones step 3
answers: on a 66661-row LP (sing44) whose unperturbed solve declined for
accuracy after 2767 pivots, the standalone solve from the entry basis ends
Optimal in 1574; of 498 small LPs declined for dual infeasibility after
the shift removal it answers 180, of 44 declined for a rejected pivot or
that reason 15 (replays of dumped declined requests, every answer the
native solver's status and objective). On the measured node LPs (30 runs of six
decline-heavy instances, 5.2 million node-route solves, 1424 declines
without the chain) the reached basis answered 1319 of the 1505 solves that
entered the chain and the entry basis 141 of the other 186; 45 declined.
Left out, by measurement:

- **Unproven infeasibility**: the reason is a property of the LP at its
  tolerances, not of the path. The two steps answered 3 of 89 such solves;
  the native solver ends them Infeasible in 0 to 2 iterations.
- **A raised Markowitz threshold** in the restarts (the accuracy path's
  step, section 3): no more answers than the ordinary threshold. The
  measured declines are not factor error; a rejected pivot or a wrong sign
  after the shift removal returns from a fresh factor of the same state.
- **The entry perturbation in the first two restarts** (pair trees, whose
  first attempt is perturbed): with it the restart from the
  entry basis repeats the declined path (6 answers on 45 generalized
  interdiction instances x 3 seeds, against 262 without). Perturbing only
  the restart from the reached basis moved neither the declines nor the
  trees beyond noise (nodes 0.984 of the chain-less engine's, against 0.987
  unperturbed).
- **A third restart from the slack basis** with the entry perturbation:
  it answered 10 of the 126 solves the two steps left, at 130 iterations
  per try, more than the native re-solve of a decline costs.
- **Accuracy, drift, factor failure**: not seen on the measured LPs; they
  decline at once, after their own in-solve steps (refactor and the raised
  threshold; refactor and recompute; rank repair).

## 8. Dual phase 1

Wrong-signed reduced costs of unboxed nonbasics beyond kPhase1ShiftLimit
tolD are not shifted. The engine runs one of: shifts only (a test setting),
artificial bounds on the original LP, or the auxiliary problem (boxed and
fixed variables to [0, 0], free ones boxed); the adaptive mode learns from
the primal cleanup after shift-path solves and runs the auxiliary problem
on every large wrong sign on LPs with at least phase1LargeRows rows, where a
phase 1 cut by a limit resumes at the next warm solve. A start from the
slack basis takes phase 1 at every size: it has no history, its large
wrong signs are the LP's own costs, and shifting them away runs the dual
loop on another LP whose shift removal leaves the LP to the primal
cleanup. For the same reason a solve that meets more than
kPhase1SwitchIters large wrong signs at once takes phase 1 whatever the
LP's history: each shifted column that stays nonbasic is dual infeasible
after the shift removal and costs the cleanup at least one pivot, so the
count alone predicts a cleanup above the switch level (a warm re-solve
after new costs for every column). The entry perturbation of a solve that enters with the
auxiliary phase 1 pending is applied when that phase 1 ends: its repair
would shift the pending wrong signs away (the reference solver also
perturbs only in phase 2). Pair-tree node LPs take the artificial box as
the phase-1 side below that size. Artificial bounds are released before any return and
never checkpointed.

Wrong signs that follow a basis repair (a factorization that replaced
singular columns by logicals) are shifted at every size, never handed to
phase 1. They come from the repair: the removed column and the duals the
inserted logical moves. Phase 1 prices exactly those, pivots the removed
column back into the basis the repair found singular, and the next
refactor removes it again; on LPs with near-parallel columns this
alternation can restart phase 1, which moves every nonbasic to its
auxiliary bound, dozens of times within one solve. The reference solver
likewise restores dual feasibility after a rebuild in phase 2 by bound
flips and cost shifts.

## 9. Verification and certificates

### 9.1 Optimal

Before Optimal the engine recomputes x_B and d from the current factor
when the drift or the objective error asks for it, polishes basics that
violate a bound by more than a small fraction of tolP, and verifies primal
and dual feasibility. The verification is incremental after a fully
verified Optimal (only variables, rows and dual rows that moved are
re-checked, with row-wise delta updates of the verified reduced costs) and
full after a refactor, a recompute, a cold restore or when the dirty work is
large; a restore by tag keeps the incremental base and marks the
differences dirty.

A failed verification refactors, recomputes x_B and d and lets the loop
finish. When the verification fails a second time in the same solve, the
refactor did not help: the check that fails is then the reduced cost of a
basic column, c_j - y^T a_j recomputed from y, which is the residual of
y^T B = c_B. Its size is the backward error of one solve with this basis
and these costs, not accumulated update error. With costs of 1e7 the sum
of the magnitudes of its terms is about 1e7, and a residual of 150 units of
rounding of that sum is 2e-7: above tolD plus the (nnz + 64) units the
check allows for the rounding of the sum itself. From the second failure on
every fresh y of the solve takes two steps of iterative refinement
(residual on the basic columns in extended precision, correction through
the current factor), and the loop returns to the same verification. A
third failure declines (drift).

The refined y is not trusted, only checked. The verification does not look
at how x and y were obtained: it takes the basis statuses, x and the row
duals, recomputes every row activity and every reduced cost from the
matrix, and accepts when every column and row is within its bounds at
tolP, every nonbasic reduced cost and row dual has the sign of its status
at tolD and every basic reduced cost is zero at tolD, each in original
units and with only the rounding of the check's own sum allowed on top.
Those are the optimality conditions of the LP at the two tolerances, so an
answer that passes is Optimal by the same standard as any other, and the
exported duals are the ones that were checked. Only a solve that would
have declined is touched: the first failure keeps its plain refactor, and
a solve that passes after it is bitwise what it was.

### 9.2 Infeasible

With no ratio-test candidate, ybar = sign(delta) rho is unscaled to
original rows, z_j = ybar^T a_j and z_{n+i} = -ybar_i, and
M = sum_j max(z_j l_j, z_j u_j) over all variables (an infinite side with
z_j != 0 means no claim). Infeasible iff
M + tolP (sum |z_j| + sum |ybar_i|) < 0 with compensated summation and a
rigorous rounding margin, i.e. infeasible with every bound relaxed by tolP
(certified). Otherwise (node LPs, since 2026-11-15), after the artificial bounds are
released and a fresh factor retried, the claim needs the leaving variable's
violation and the gap -M both above the tolerance the row was selected
with (tolP in the variable's original units), absolute, and the rounding
bound errM of M within 1e-6 of the gap, so the ray proves infeasibility of
the LP as given beyond rounding (the native dual simplex's standard, at
the row selection's threshold); the λ-cleanup lane
(`certifiedInfeasible`) and every ray this refuses decline (unproven
infeasibility), unless the recovery chain's tolerance claim answers them
after the chain (section 7.2). The ray is exported negated as row multipliers with every
claim; see [beers_lp.md 4.7](beers_lp.md#47-the-infeasibility-rule).

### 9.3 Unbounded

Primal phase 2 claims Unbounded only for an unblocked direction whose cost
and every row activity have exact signs (`ExactSign.h`: error-free
products in a floating-point expansion). Any sign that cannot be decided,
including under fast-math or a non-default rounding mode, declines. A ray
with nonzero residues on rows bounded in their direction is refined (B^-1
a_q, residual in exact arithmetic, at most two steps); a ray whose residues
are then each within the a-priori rounding bound of their rows is kept,
and the recovery chain claims it only after every attempt declined
(`Result::proof = tolerance`; the rule and what it proves:
[beers_lp.md 2.7](beers_lp.md#27-certificates)).
Zero-cost rays whose wrong sign is rounding noise of y are re-checked with
refined duals and exempted within tolD. An entering column of the primal
cleanup or primal phase 2 whose wrong sign is within tolD and whose only
pivots are below the pivot tolerance is exempted the same way
(`exemptSmallPivot`; [beers_lp.md 2.7](beers_lp.md#27-certificates)): within tolD the point
is optimal by the exit's own criterion, and the unboxed rule's tighter
threshold stops asking for that column instead of declining the solve.

### 9.4 Cutoff

L(y) = offset + sum over j with d~_j != 0 of min(d~_j l_j, d~_j u_j), with y
from the current basic costs (first the original costs, then the shifted
ones) unscaled to original units, cleaned of noise entries and of entries
that point at an infinite row side, d~ from the original costs, every bound
relaxed by tolP and compensated summation with a rounding margin. An
infinite selected bound means no claim. A cheap screen (c^T x at the
current point) gates the full check, which backs off after failures.

## 10. Edits

- **Bound edits**: tightenings keep dual feasibility (an edited nonbasic
  moves to the endpoint its d sign demands); all moves are batched into
  one FTRAN, basic edits only re-mark infeasibility. With no infeasibility
  left the solve returns Optimal without pricing.
- **Cost edits**: nonbasic d_j moves by the change; basic changes move y
  (one BTRAN + PRICE). A primal feasible, dual infeasible result runs primal
  phase 2 (Devex pricing, Harris with flips, lazy bound perturbation).
- **Row events**: appended rows enter with basic slacks without a refactor
  (eliminated outside the epoch until the next refactor); deleted rows are
  exchanged into the basis when active and kept as ghosts by the factor;
  checkpoints of another row set are reconciled by row id at activation.
- **Column and coefficient edits** are not taken in place: logical
  variables are numbered after the structurals (v = n + i), so a column
  event renumbers every logical, and factor epochs and checkpoints hold
  the old matrix. The caller loads the edited model and starts from the
  carried basis (appended columns nonbasic at a bound, free ones at zero),
  with `Method::kPrimalIfFeasible`. For a deleted basic column
  `replacementLogicals` names the nonbasic logical with the largest entry
  (scaled) in that basis position's row of B^-1: its column -e_i has the
  pivot -(B^-1)_{r i} at that position, so the basis stays nonsingular
  when one column goes; the install's refactor replaces what is still
  dependent when several go.

## 11. Checkpoints

A checkpoint is lean: head, statuses, x, d, DSE weights, the shift and
wrong-sign lists and the infeasibility list with its values, plus a
FactorMark; positions are rebuilt from head, bounds and costs from the
loaded model plus the checkpoint's sparse difference lists. A state reached
from a base checkpoint only by zero-pivot solves shares that base and is
restored by a full bound diff. A retired factor epoch still held by
checkpoints sleeps (its eta pools shrink to their live entries) and wakes
for a restore; the byte figures the bounds read count it awake, so sleeping
changes no decision.

## 12. Memory accounting

`MemoryTally` counts the bytes the engine objects retain, every engine,
checkpoint, factor epoch (L/U, eta file, maps, A21 copies) and LP table
once, however many owners share it (a table shared by two workspaces is
counted in the tally of each; its mark is atomic, since the two tallies may
run on different threads); a checkpoint's bytes are by capacity,
stored at checkpoint time (`Checkpoint::heldBytes`). The tally is const: the
epoch sleep of section 11 (`Engine::sleepRetiredEpochs`, `SleepStats`)
runs on each state just before the tally counts it, in the same walk, so an
epoch's resident bytes are read after its sleep as when all sleeps ran
first (2026-11-15: one walk over the kept states instead of two). An incremental
tally can keep a snapshot's figures without walking it: `SnapshotPart`
(`Engine::snapshotPart`: own bytes, checkpoint and its holder count and
bytes, the epoch it pins, its row set) holds until a call on the snapshot
changes it, and `MemoryTally::addUnique` / `addEpoch` / `addTable` count
such figures in a tally (the incremental memory tally: the adapter's sealed
kept states). The figure a bound reads counts a
sleeping epoch awake (`FactorEpoch::bytes()`); `residentBytes()` and
`MemoryTally::resident()` are what is held. The tally includes `sizeof`
of the engine, checkpoint, factor-epoch and eta-file objects, so a change of
those object sizes moves every bound that reads it. The bounds themselves
(checkpoint cache, kept starts, the tree-memory stop) are the adapter's:
[beers_lp.md, section 5](beers_lp.md#5-kept-starts-and-the-memory-budget).

## 13. Files

Engine (`beers/lp/`, no native-solver names):

| file | contents |
|---|---|
| `Config.{h,cpp}` | `Config`: every `DualSimplex` setting with its default; `Config::defaults()` parses the `BEERS_LP_*` environment once per process, each engine copies it (`DualSimplex::config()`) |
| `Env.{h,cpp}` | the process-wide snapshot of the `BEERS_LP_*` variables |
| `PrimalPhase1.cpp` | primal phase 1 and the `Method::kPrimal` entry from a primal infeasible state (section 7.1; `DualSimplex` members) |
| `DualSimplex.{h,cpp}` | the dual simplex (sections 6-10): `iterate()` runs a pass as `passChecks`, `chooseRow` (CHUZR), `optimalityExit`, `prepareRow` (BTRAN, PRICE), `tieLadder`, `chooseColumn` (CHUZC), `ftranColumn`, `prepareUpdate`, `flipBounds` (BFRT), `updateIterate`, `changeBasis`, `checkStall` (forced inline into `iterate()`, `BEERS_LP_LOOP_STEP`: out of line they cost 0.6-0.9 % of a run, 2026-11-13); `DualSimplex.cpp` holds the loop with the steps, CHUZR and PRICE, the shifts the loop makes, the entry perturbation and `finish`; `Counters` with enum-indexed arrays |
| `DualSimplexModel.cpp`, `DualSimplexBasis.cpp`, `DualSimplexShifts.cpp`, `DualSimplexVerify.cpp`, `DualSimplexRecovery.cpp`, `DualSimplexCheckpoint.cpp`, `DualSimplexBound.cpp`, `DualSimplexCertificates.cpp`, `DualSimplexExports.cpp` | `DualSimplex` members by concern: load, sizing, row events and layout; refactor, fresh values, DSE weights, dual infeasibility repair, basis install and bound edits; unboxed shifts, dual phase 1 and shift removal; Optimal verification and the exit scan; solve entry points, the recovery chain and the crash; checkpoints and activation; the Lagrangian bound and the cutoff; Farkas, tolerance and ray certificates; exports and basis queries |
| `PrimalPhase2.cpp` | primal clean-up, cost edits and primal phase 2 (sections 7, 7.1; `DualSimplex` members): `primalPhase2()` as `primalChecks`, `primalPrice`, `primalRatio`, `primalFlipOrRay`, `primalPivotRow`, `primalUpdate`, `primalEndIteration`, `primalExit` |
| `DualSimplexInternal.h` | the helpers the `DualSimplex` units share (not installed) |
| `BasisFactor.{h,cpp}` | the basis factor (sections 3-5): epochs, refactor, PFI solves and updates, exchange, marks, the cost rule, the solve dispatch |
| `BasisFactorCompact.cpp`, `BasisFactorFt.cpp`, `BasisFactorLayout.cpp` | compact eta epochs; Forrest-Tomlin epochs and the mode rule; the live row layout over an older epoch (same class) |
| `BasisFactorImpl.h` | bounds-check macros and timer helpers of the four factor units |
| `MinorFactor.{h,cpp}`, `MinorUpdate.{h,cpp}` | the minor LU (`MinorBuilder::run`: setup, input, singletons, compaction, Markowitz and the dense tail) and its Forrest-Tomlin update |
| `EtaFile.{h,cpp}` | the full and compact eta files, their sleep records (`SleptBuffer`) |
| `Engine.{h,cpp}` | workspaces, checkpoints, snapshots, the memory tally (sections 11, 12) |
| `RatioTest`, `LpData`, `DualState`, `IndexedVector`, `SolvePathModel.h`, `Tolerances.h`, `ExactSign.h`, `Decline.h`, `Timers.h`, `Bits.h` | ratio test, scaled model, state, sparse vectors, path model, tolerances, exact signs, statuses, kernel timers, bit helpers |

Build: the loop steps of `iterate()` are declared `BEERS_LP_LOOP_STEP`
(`inline __attribute__((always_inline))`, `__forceinline` on MSVC) in
`DualSimplex.h` and defined only in `DualSimplex.cpp`, so `iterate()`
compiles to one function as before the split; the shared library is linked
with `-Bsymbolic-functions` on Linux so the engine's cross-unit calls are
direct. Both change the call path only (bitwise); together B&B 0.991
against the out-of-line form (2026-11-13). The `primalPhase2()` and
`MinorBuilder::run` steps stay out of line: they measured no cost.

Route units (`beers/lp_iface/`, private to `BeersLpRoutes`, the routes
that drive the engine behind the solver object) and the MIP-side
units that drive the routes: [beers_lp.md, section 1.2](beers_lp.md#12-files-and-classes).
