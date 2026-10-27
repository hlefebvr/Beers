# Frozen plan: affine exchange-policy minorants on ten old saved points

Separate source-only follow-up to the fixed seven-case constant-floor screen.
Its21-LP script, prototype, receiver rules and results are unchanged. The new
numerical path is unexecuted. Root will schedule it AFTER all63 native
slack-clause CGLP timing logs, never concurrently with native timing/builds.

## Fixed data, source selection and limits

Use all10 records in `results/or15_root_price_points/points.json`, five OR15
cases with two saved observations each. Retain the stage strings verbatim.
In particular `kRoot-kFirst-native-origin-unasserted` has unasserted exact
native origin; `kRootDone-before-deferred` describes that OLD capture. Neither
is called a current native root point. These observations predate the current
native CGLP source and cannot establish its current root closure.

For each case use the SAME three deterministic raw-data receivers as the
constant-floor screen: highest profit; highest profit/sum normalized resource
use excluding the first; highest profit/max normalized resource use excluding
the first two. Resource normalization is F_si/b_s. Exact score ties use lexical
follower name. Zero-resource items sort ahead of finite efficiency ratios,
then by profit/name. Receiver names must agree at both saved points. There
is no selection by filename, stage, seed, violation, old witness or outcome.
Directions are donor-free d=e_i and q_i=0 without loss. Include EVERY positive
resource change, at most16 branches on these15-resource models.

At most3 LPs per point and30 across the complete dataset. Each point gets
10seconds including raw validation, receiver selection, LP setup, solve and
exact proof/mapping repair. Each LP gets at most3seconds including its own
setup and200000simplex iterations. Use one solver/BLAS/OpenMP thread and run
points sequentially. Stop starting LPs at the per-point allowance. Persist
every refusal, failed/no-guidance/interrupted solve and unattempted receiver.
Record actual elapsed times and overruns; Python/C-extension completion and
artifact writing are not hard real-time guarantees. No extra retry, receiver
replacement, direction search, native probe or witness optimization follows
the results. Initial JSON read/setup is charged to the first point.

## Before any point's solve

Read the original MPS/AUX through the strict existing exact reader and check
both hashes against the native census. Verify positive identical original
objectives, raw boxes, leader-only budgets, resource signs/capacities and the
unit-gate bijection. All five cases must belong to the unchanged generic
LP-LP eligible class. Original integer types are relaxed as in LP-LP; this
experiment makes no MIP-LP inference.

Reorder ALL canonical item arrays to the saved `follower_names` and verify
saved `gate_partner_names` and profits exactly. Match each raw F row TOGETHER
with its b against the original named resource rows, consuming each match
once. Preserve a deterministic named match for identical duplicate row/RHS
pairs, which are mathematically interchangeable. Do not pair separately
sorted coefficients and capacities or reuse indices from AUX-order collect
in a native-order dump.

Check every original x/y column name and value against the stored full KKT
point, the named point map and the saved leader/follower vectors. Check saved
availability is its binary64 subtraction1-x. Reconstruct exact rational
a_bar=1-x from ORIGINAL stored x for guidance, rather than treating the
rounded a field as a second independent point. Report exact unit-box, gate,
resource and leader residuals. The point supplies guidance only and need not
be exactly feasible; gross unit-box mismatches are refused. No point status,
price, incumbent or captured bound is a cut-validity premise.

## LP and independent certificate

For fixed q with0<=q<=1,Fq<=b, use the already derived feasible one-step
policy V_q(a)=min_t[C_t+h_t(q)'a]. Optimize q,beta,v and separate nonnegative
lambda_t,mu_t for every branch:

```
maximize beta+v'a_bar,
0<=q<=1, Fq<=b, q_i=0,
0<=v_j<=p_j, beta free,
W'lambda_t-mu_t <= h_t(q)-v,
beta <= C_t+(W1-B)'lambda_t-1'mu_t             for EVERY term t.
```

The v box is a finite, NONEXHAUSTIVE guidance restriction. Failure to separate
does not rule out a minorant with negative or larger coefficients, another
receiver, or a more general follower policy. It makes the LP objective bounded
even when the old point has tiny primal residuals. No old floor/cut is silently
inserted into this master, and there is no incumbent cutoff.

The solver supplies guidance only. Independently clip/scale q to an exactly
feasible fixed vector. Choose the ACTUAL binary64 v coefficients, clip them
into[0,p], and then recompute every branch from effective q and stored v.
Clamp finite candidate lambda nonnegative; mu is retained only as numerical
guidance, not needed by the proof. For every branch compute exactly

```
ell_t=C_t+(W1-B)'lambda_t
      +sum_j min(0,h_tj(q)-v_j-(W'lambda_t)_j),
beta_safe=min_t ell_t.
```

This is a finite-box Lagrangian proof for all a in the genuine global leader
domain. It trusts neither LP status/objective, beta, link residuals, mu nor
a cached validity flag. ALL expected branches must be covered. It proves
p'y>=beta_safe+v'a for every true continuous follower optimum.

## Mapping, replay and metrics

Publish the original-space row

```
p'y+sum_i v_i*x_partner(i) >= beta_safe+sum_i v_i.
```

Use the SAME stored v for x coefficients and the availability constant.
Original profit coefficients must be exactly representable in binary64 on
this conservative subset. Accumulate RHS in exact rational arithmetic then
round down. Drop a positive coefficient only if it is below the represented
default backend threshold enlarged upward; subtract its genuine unit upper
bound contribution from RHS. Retain the exact compensated RHS, emitted row,
omission map and every branch proof. Recompute original-point violation from
the emitted coefficients/RHS and ORIGINAL named x/y values. This includes
any weakening from representation and omission.

Report certified/expected term counts, solve status/iterations/time, exact
required profit, exact delivered violation, L1-normalized violation and a
fixed positive-delivery threshold1e-6. Also compare the published demanded
profit at the old leader with the inherited logged uniform-floor interval
from `results/high7_global_menu/analysis.json`. Check the producer text against
its old raw log, save its hash, and allow one last printed decimal unit on
either side. This comparator does not affect receiver or LP selection.

Old-point separation can merely reproduce a floor the old point lacked.
A demand above that logged interval is stronger at that specific leader
than the logged constant guarantee; it does NOT prove nonimplication by all
old primal/SD/cut rows or dominance over weighted/local radial policies.
No runtime, current-root or automatic release claim follows from this screen.

Replay uses standard-library rational arithmetic and ZERO LPs. It rereads
original inputs once per instance, validates hashes/names/gates/resource+RHS
pairings again, rederives every certificate, and checks the exact binary64
original row and its stored-point evaluation. Preserve every negative case.

## Pure controls and commands

`--self-test` has run with `python3 -S`: exact branch certificates, nonzero v,
negative beta, reversed gate partners, analytical true follower controls,
tiny positive omission compensation, and mutated cached beta/proof v/RHS
refusal. Binding tests reject capacity-only permutation, profit permutation,
gate swap, availability mutation and named original-point mutation.

A three-item pure control also shows why the affine path is distinct from
a constant floor. With equal profits, resource2*sum(y)<=1 and sum(a)>=1,
every fixed single-receiver direction has constant guarantee<=1/4. For
d=e0,q=(0,1/4,1/4), v=(1/4,0,0), the exact minorant is1/4+a0/4, reaching1/2
at a=e0. Uniform radial already gives1/2 globally there; this control proves
the distinction, not superiority after uniform radial.

Safe source checks during timing:

```sh
python3 -S research/lp-lp-cuts/scripts/screen_exchange_recourse_affine.py \
  --self-test --output research/lp-lp-cuts/results/exchange-recourse-affine-selftest.json
python3 -S research/lp-lp-cuts/scripts/screen_exchange_recourse_affine.py \
  --prepare-only --output /tmp/exchange-recourse-affine-queue.json
```

ONLY AFTER root schedules the post-CGLP-timing diagnostic:

```sh
python3 research/lp-lp-cuts/scripts/screen_exchange_recourse_affine.py \
  --solve --output research/lp-lp-cuts/results/exchange-recourse-affine-screen.json
python3 -S research/lp-lp-cuts/scripts/screen_exchange_recourse_affine.py \
  --replay research/lp-lp-cuts/results/exchange-recourse-affine-screen.json
```

All paths are relative to the solver worktree. The mathematical foundation
and primary literature links are in [the original source proposal](exchange_recourse_policy.md).
This is a standard robust affine-minorant construction specialized to the
fixed feasible recourse policy; no novelty claim is made.
