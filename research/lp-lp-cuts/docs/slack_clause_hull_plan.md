# Bounded slack-clause disjunctive-hull screen

Prepared source only. The new script has passed an AST syntax check; it has
not been imported or executed, and no CGLP, build or native solver run has
been launched. Root can queue the following ten-second diagnostic between
timing campaigns. No result or mathematical-novelty claim is made here.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 \
  research/lp-lp-cuts/scripts/prototype_slack_clause_hull.py \
  --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or-high14 \
  --output research/lp-lp-cuts/results/slack_clause_hull/screen.json \
  --seconds 10
python3 -S research/lp-lp-cuts/scripts/prototype_slack_clause_hull.py \
  --replay research/lp-lp-cuts/results/slack_clause_hull/screen.json
```

The default fixed input is
`results/common_slack_rank/fixed-screen.json`. Its compact proof inputs
contain all four saved OR_6 rank-face witnesses and the two OR_6 old
slack-conflict witnesses. This is the complete selected six-point cohort;
there is no new witness search, clause mining, branch closure, objective
optimization or extra separation round. The script uses at most one
already certified slack clause per point and at most six CGLP attempts.

## Scope and controls

The prior [unit-only clause CGLP experiment](conic_exchange_cglp_screen.md)
exactly recovered the corresponding box-sum conflict on all ten original
points. This extension adds a genuine resource-slack disjunct and changes
the fixed guidance points. It does not erase that negative, establish that
a tableau separator would help, or introduce new disjunctive theory.

The common domain P contains only original primal packing constraints in
`z=(availability a, follower y)`: all genuine leader budgets transformed
with `x=1-a`, all follower resources, `y<=a`, and exact unit boxes. There
are no duals, cutoff, objective-floor constraint, native solver changes or
incumbent assumptions. Existing cut/floor families are checked at the
witnesses for attribution, rather than silently inserted into P.

Each independently certified strict direction gives the union

```
a_i-y_i = 0 OR y_j = 0 for some positive-weight donor j
OR b_s-F_s*y = 0.
```

All blockers are nonnegative on P, so each term needs just its opposite
`<=0` face inequality. The two old slack witnesses use their own saved
certificates as positive controls. A rank witness selects, before any
CGLP result, one saved clause whose blockers are all strictly positive:
maximize its ordinary slack-row exact L1-normalized violation, then break
ties by receiver, donor tuple and omitted-resource index. If no saved clause
has all-positive blockers, the point belongs to a branch for every saved
clause and is recorded as structurally nonseparable by these individual
unions. There is no replacement search. The positive controls receive the
first optimization attempts within the global budget.

## Exact source alignment before optimization

The script reparses the original MPS/AUX files using standard-library exact
arithmetic. It validates native follower-name order and profits, unit boxes,
exact gate partners, the original objective and all leader budgets. Every
saved resource **coefficient row and capacity together** must identify one
unambiguous original MPS row. The reconstructed F and b use the exact saved
raw resource order. This prevents attaching a resource-slack term to a
different capacity or coefficient vector. Full source hashes and the
ordered original resource names are retained.

All six saved rational points must satisfy every reconstructed P row
exactly before the first CGLP. They are neither clipped nor silently
repaired. Candidate source directions and unit-triangle proofs are replayed.
The script separately evaluates saved unit, plain slack, unit-triangle
rank, common-resource slack-rank, both constant global floors and their
floor-capped slack/rank variants. Floor validity is inherited from the
previous certified artifacts; the new script does not recompute their
global optimization proofs.

The four rank witnesses already violate a saved unit-rank inequality;
the two slack positive controls already violate their saved plain slack
inequality. Consequently a positive CGLP result at these points does not
by itself prove additional content beyond the intersection of all old
families. The artifact reports that distinction explicitly. It also
compares exact coefficient/RHS proportionality with the selected box-sum
row and its exact L1-normalized violation. The scope is saved families,
not a complete enumeration of every possible exchange or follower policy.

## Certificate independent of LP status

The numerical CGLP asks for one common `gamma'z>=delta` and nonnegative
Farkas multipliers for each term. A common L1 coefficient normalization
bounds the numerical objective. Numerical equalities and optimal status
are guidance only.

For every finite returned multiplier vector, negative numerical entries
are replaced by zero, and the actual binary64 values are converted to
exact `Fraction`s. For term t, the original rational inequalities
`A_t*z<=b_t` imply

```
(-mu_t*A_t)'z >= -mu_t*b_t.
```

The certificate assembler sets the common coefficient j to the maximum
of those exact term coefficients, and the common RHS to the minimum of
the exact term RHS values. Since all z are nonnegative, this row is valid
on every disjunct for **any** nonnegative multipliers. No LP feasibility,
success flag, dual tolerance or presumed exact equality enters the proof.
Final binary64 coefficients round upward and RHS downward, checked by
exact Fraction comparisons. Both the original rational witness and its
rounded binary64 guidance are evaluated separately.

The artifact stores sparse hexadecimal binary64 multipliers and exact and
represented rows. `--replay` verifies the input hash, recomputes the old
family checks and source clause certificate, reconstructs each per-term
combination, repairs the common row again, and checks both violations
without importing numerical packages or invoking an optimizer.

An analytic zero-LP instrument independently tests this assembler on
`[0,1]^2` with `z0=0 OR z1=0`: explicit nonnegative term multipliers give
`-z0-z1>=-1`, violated by exactly 1/2 at `(3/4,3/4)`. The two saved old
slack witnesses provide additional live CGLP positive controls when their
attempts complete. Failure to separate them is reported, not interpreted
as evidence that all slack-clause hulls are weak.

## Work allowance and interpretation

The global computation allowance is at most ten wall seconds, including
input parsing, source alignment, exact old-family checks, lazy numerical
imports, CGLP attempts and exact certificates. A POSIX timer stops work
when it expires. Each CGLP uses one HiGHS thread and at most one second
from the remaining allowance. No LP is launched after budget exhaustion.
Final artifact serialization follows the compute timer; its elapsed I/O
is not presented as solver time. Budget-exhausted and inactive cases remain
in the six-point artifact. Solver status and whether an exact separating
row was actually recovered are distinct fields.

An optimal numerical CGLP returning no useful exactly repaired row means
no separating row was recovered by this attempt. It is not an exact
certificate of hull membership or global nonseparability. Only an exact
zero blocker supplies the latter branch-membership argument. A positive
point violation is a polyhedral mechanism observation, not native runtime
or bound improvement. Review the full artifact and both positive controls
before deciding whether any native multi-term tableau work is justified.
