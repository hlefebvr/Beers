# Independent implementation review

This review covers the response-map generators in `hinges.py` and
`partition.py`, the spatial search in `tree.py`, and the root/node diagnostic
in `experiments/benchmark.py`. It also records numerical regressions repaired
during review. The certificates and LP oracle use floating-point arithmetic;
they do not establish rational or interval-arithmetic validity.

## Mathematical checks

For the hinge map `T(z)=Kz+k+r max(0,a z+beta)`, the two cells cover the
domain, including their shared boundary. The rowwise Farkas equations in
the implementation imply follower feasibility on each nonempty cell.
The scalar constraint `d r<=0` makes the follower cost the minimum of its
two affine extensions. Therefore both returned linear inequalities follow
from follower optimality, even when one split cell is empty. An affine
extension need not itself be a globally feasible response: its cost is
still a global upper bound on the feasible hinge response's cost.

For partitioned maps, each cell has its own follower-feasible affine
response and its own nonnegative certificate bounding response cost by
the common affine cap. The signs of both certificate systems were checked
against their defining inequalities. Continuity across cell boundaries is
unnecessary. The caller must supply a cover: the general cell API does
not verify that arbitrary supplied cells cover an intended domain.

With unrestricted coefficients and the same fixed split, the partition
formulation contains every hinge solution: use its two affine pieces and
one common affine majorant of their concave cost. This containment should
not be asserted without qualification when `norm_limit` is supplied.
Hinge limits apply to `(K,k,r)`; partition limits apply to each actual
cell map and also the global cap. These are different bounded families.

For lifted domains, response maps depend only on original `(x,y)` while
certificates use all lifted coordinates. Validity requires every original
bilevel-feasible point to admit at least one feasible lift. The bounded
dual construction uses an existential optimal-dual-vertex selection,
which supplies that property; it does not bound every optimal dual ray.

## Repaired regressions

1. **Lost bounds after tolerance pruning.** The original search discarded
   bounds from nodes pruned within the optimality tolerance, then reported
   `lower_bound=upper_bound` once the queue emptied. For follower `y=x`,
   `x in [0,1]`, high-point bound `y<=2`, leader objective `-1e-7*y`, and
   tolerance `1e-6`, it reported `-5e-8` as a lower bound although the exact
   optimum is `-1e-7`. Pruned bounds are now retained. The resulting interval
   can be within tolerance while preserving a mathematically valid bound.

2. **Unnormalized follower objectives in incumbents.** With follower
   objective `1e-12*y` in the preceding example and leader objective `-y`,
   the original fixed-x equality was treated as zero by the LP solver.
   It admitted `y=2` at `x=0` and returned an invalid incumbent of value `-2`
   against the exact optimum `-1`. Both follower optimization and incumbent
   optimality equations now use normalized objective units. Returned follower
   `.fun` and sensitivity marginals retain the actual objective units.

3. **Node-budget accounting.** Evaluating both children unconditionally
   exceeded even node budgets by one. Uncomputed children now retain their
   parent's valid bound in the queue. Analytic tests exercise caps 1--4.

4. **Uniformly scaled binding rows.** A row `1e-10*y>=0` could disappear
   within absolute LP tolerances, invalidating the follower oracle and
   policy certificates together. The model now stores positively normalized
   follower and upper rows. Tests cover original row scales `1e-10` through
   `1e10`, and adversarial tests extend to `1e-12` and `1e12`. Dual units refer
   to stored normalized rows.

5. **Near-tangent direction minorants.** A small blocker coefficient `k`
   can amplify an apparently small residual in `k*q<=slack` into a large
   error in the projected cut. Unsafe near-tangent directions are now
   rejected explicitly. Remaining certificates are checked after division
   by each `k`, and every normalized blocker inequality receives a separate
   robust LP validation. Small blockers are never silently omitted.

6. **Nearly constant McCormick RHSs.** Outward padding of an exactly
   constant RHS produced almost duplicate McCormick faces and a false
   presolve infeasibility on seeded instance 97. Exactly constant affine
   RHSs now retain their exact constant bounds. The baseline ordering test
   covers 100 varied small instances and objective unit changes.

## Targeted verification and interpretation

Thirty-six hinge/partition cuts from fully inactive split cells, zero splits,
and fixed leader boxes were checked against the independent optimal-face
oracle without numerical rejection. Tree regressions use known analytic
optima, independently of that oracle. Adversarial scaling tests also check
known exact follower optima, avoiding agreement between two solvers that
drop the same constraint.

The benchmark validates every cut before adding it, records rejected
certificates, and rejects accepted cuts that exceed its oracle tolerance.
Its `max_oracle_violation` field currently aggregates all oracle-checked
candidates, including rejected candidates; it should not be described as
the maximum violation among accepted cuts. Timing includes exhaustive
small-instance certificate construction and oracle validation, so it is a
research diagnostic rather than a competitive-solver comparison.

Uniform row scaling and objective normalization do not resolve every
possible poorly conditioned geometry or variable scaling. Numerical
certificate rejection is an intentional outcome. The small-instance oracle
still has floating-point rank, LP-feasibility, and dual-positivity tolerances.
Claims of exact symbolic certification or unrestricted numerical invariance
would exceed the implementation.
