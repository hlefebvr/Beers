# Experimental packing resource-price search

The generic `HiGHSBilevelSolver::solve()` automatically selects resource-price
spatial search when the original model satisfies the continuous packing
interdiction detector. CLI and C++ API users need no backend or branching flag.
The selection is enabled by default and runs before bilevel presolve or KKT
construction. A matched benchmark is required before making a production
performance claim.

```bash
build/bin/highs-bilevel -i /path/to/instance -t 60
```

The log prints `[packing-price] active:` for an accepted model. Unsupported
structure and `mip-lp` continue through the KKT solver with a refusal reason.
Explicit raw `--highs-option` overrides, KKT presets, registered user heuristic callbacks,
requests for KKT model/solution dumps and already constructed KKT models also
keep the KKT path, so those requests remain effective.

The current specialized search uses one effective thread, including when
`-j` permits a larger thread budget. KKT branching, cuts, PADM, presets and
KKT heuristic controls apply when KKT is selected. The configuration banner
shows automatic selection before parsing; the selection line after loading
identifies the actual backend.

`--no-packing-price-search` (or `Options::packing_price_search(false)`) is an
optional KKT comparison/debugging override. `--packing-price-search` is a
redundant positive override retained for compatibility. `--packing-price-gap`
may set the specialized stopping tolerance without an enabling flag; it is
incompatible with the disabling flag.

## Accepted model

In follower-item order the model must be exactly

\[
 \min_{0\le x\le1,\ Lx\le d}\;
 \max\{p^Ty: Fy\le b,\ 0\le y\le1-x\}.
\]

The detector reads the original `InstanceData`, before bilevel presolve.
It requires positive profits and capacities, nonnegative packing matrices,
unit variable boxes, leader-only packing budgets and a bijection of
`x_j+y_j<=1` rows. Leader and follower objectives must match in the stored
maximize convention, with zero leader-variable coefficients, objective
constant and quadratic terms. Original integer types are allowed only when
that level is effectively relaxed; the CLI admits only `lp-lp`.

No filename or OR-family naming convention enters detection. Missing links,
additional mixed rows, equalities, negative packing coefficients, other
objectives and original ranged rows are refused. The loader records ranged
row provenance because its ordinary leader-row path currently retains only
one side. Leader columns can be permuted relative to follower items; returned
`x` is mapped back to original leader order.

## Reduced problem and bounds

Follower LP duality gives an equivalent minimization over nonnegative
resource prices `pi` and item-cap prices `q`:

\[
 \min\ b^T\pi+\sum_j(1-x_j)q_j,
 \qquad F^T\pi+q\ge p.
\]

For any fixed `pi` an optimal representative has
`q_j=max(0,p_j-(F^T pi)_j)`. A feasible upper bound `U` permits the
optimality-preserving price box `0<=pi_i<=U/b_i`. Positivity of capacities
is essential to this cap.

Each box supplies outward-rounded canonical bounds on `q`. With
`r=1-x`, the relaxation uses all four McCormick inequalities for
`w_j=r_j*q_j`, together with finite bounds on every column. Splitting one
resource price into two covering intervals and rebuilding the item envelopes
therefore tightens the lower bound without branching on hundreds of item
complementarity pairs.

The LP objective alone is not reported as a certified lower bound. Any
returned row multipliers define a Lagrangian bound: eliminate their
stationarity residual by minimizing it over the finite column box. Each
product and sum is enclosed with outward interval rounding, including each
column residual and its box contribution. This remains valid when
floating-point dual residuals are nonzero. Nonnegative objective
values also give the independent lower bound zero.

Upper bounds come from a leader feasible point and a nonnegative resource
price vector. Canonical cap prices are rounded outward, so `F^T pi+q>=p`
provides a feasible follower dual certificate. Candidate leader and follower
primal points are repaired inward against their respective packing budgets.
A follower primal-dual gap check must pass before recording the witness.
The reported primal bound is the guarded dual upper value; the separately
reported follower primal value is `p^T y`.

These are floating-point certificates with conservative arithmetic repairs,
not rational proofs. Builds enabling fast-math or finite-math-only compilation
are refused because their arithmetic semantics invalidate the certificates. Nonoptimal auxiliary solves, nonfinite quantities,
large residuals or an unresolved witness gap terminate without an optimal
status. Bounds and residual checks are exposed in the result API/report.

## Tree, stopping and API

The search is best first by lower bound. It scores price dimensions by their
width and affected product violations, using normalized width when all
scores are negligible. Splits use an interior LP price or the midpoint.
Alternating leader/follower LPs provide incumbent candidates.

All auxiliary solves share one wall deadline. The generic solver charges
instance construction and structural selection to the total time limit,
then passes the remaining budget to the specialized search. If a child solve is interrupted,
the parent's bound remains in the unresolved coverage until both children
have valid bounds. Pruned bounds remain in the global minimum, so pruning at
tolerance cannot turn an interrupted search into a false zero gap.

The stopping rule is
`U-L <= relative_gap * max(1, abs(U))`; the default is `1e-4`.
`packing_price::Options` also caps splits at 100000 and active boxes at
50000. CLI exit codes are 0 for a closed gap, 3 for timeout, 4 for numerical
trouble and 5 for a search limit. `Nodes` counts price splits, not KKT nodes.

The concrete public API is
[`../core/packing_price_search.h`](../core/packing_price_search.h).
It returns bounds, status, leader/follower witnesses, resource/cap prices,
residuals, LP counts and open-box counts. `HiGHSBilevelSolver` is the general entry point and selects this backend
automatically. `packing_price_result()` returns the retained result when it
ran, including after a timeout or numerical stop; its ordinary status,
incumbent, bound and node accessors are also populated. The KKT backend
returns a null packing result.

This backend does not use `ComplementarityBranchingPolicy`. That interface
selects an existing pair whose children the MIP engine fixes to zero.
Resource-price intervals and their rebuilt local envelopes require their own
spatial tree. See [`branching_policies.md`](branching_policies.md).

## Validation

`hbs_unit_packing_price` checks independently known optima, asymmetric column
mapping, primal and dual feasibility, search limits, exhausted deadlines,
invalid data and detector refusals including loader ranged-row provenance.
`hbs_packing_price_cli` proves automatic activation without a backend flag,
including a renamed model and a larger thread budget. It compares explicit
KKT controls, checks fallback and validates effective integrality on a toy
with LP-LP optimum 0.5 and
MIP-LP optimum 1. Run these in the actual changed worktree, then the full HBS
suite as specified by the development skill.


### Independent two-price test proof

For `L=(2,3,1)`, `d=5/2`, resource rows `(2,1,3)` and `(1,4,2)`,
capacities `(2,3)` and profits `(3,4,2)`, the exact optimum is 3.
A leader witness is `x=(1,0,1/2)`; `y=(0,1/2,1/2)` and follower dual
`pi=(0,1)`, `q=(2,0,0)` have equal objective 3.

For the global lower proof, write resource prices `(a,b)`. Outside the
triangle `a,b>=0, 2a+3b<=3`, the resource-price term alone is at least 3.
Inside it, `q1=3-2a-b` and `q2=4-a-4b` are nonnegative; only
`q3=max(0,2-3a-2b)` has a kink. It partitions the triangle into two
triangles on each of which the objective minimized over leader points is
concave (a minimum of affine functions). Its minimum occurs at a vertex.
The union of vertices is `(0,0)`, `(2/3,0)`, `(3/2,0)`, `(0,1)`;
their exact values are `19/4`, `32/9`, `41/12`, `3`. These leader fractional
knapsack optima have budget multipliers `3/2`, `10/9`, `5/6`, `0` and
upper-box multipliers respectively `eta3=1/2`, none, none, `eta1=2`.
Every vertex value is at least 3, completing the independent proof.

### Local native checks (2026-10-10)

A frozen executable/library pair was checked on the Mac, using the same
local instance copies as the Python prototype. All resulting bound brackets
overlap the prototype brackets. No motherbase run was launched. The selected cases recover 12 of 13
previous census timeouts; two previously solved controls also pass. This is
a selected sample, not a full rerun of the 300 census timeouts.

| Selection | Requested relative gap | Native result |
|---|---:|---|
| All ten `OR5x500-0.25_{1..10}.dat-50` | `1e-4` | All close; 61–106 price splits |
| Same complete ten-case cell | `1e-8` | All close; 150–2589 price splits |
| `OR10x100-0.25_1.dat-50`, five prices | `1e-4` | Closes with 50400 splits in a 180-second check; a preceding 120-second check remains open |
| `OR10x500-0.50_1.dat-50`, five prices | `1e-4` | Closes with 1063 splits |
| Previously solved one- and two-price controls | `1e-4` | Both close |
| `OR10x100-0.25_1.dat-0`, nine prices | `1e-4` | Remains open after 30 seconds, relative gap about `0.1155` |

The native API witnesses for the strict cell also pass an independent exact
arithmetic audit against raw MPS data, treating each exported floating-point
coordinate as its exact binary rational. Leader budgets, follower budgets,
item caps and the exported dual inequalities have no violation. Exact dual
values stay below the guarded reported upper bounds, and all strict gaps
remain within tolerance. The LP lower bounds remain floating-point interval
certificates.

The strict brackets reproduce the improved root witnesses for replicas 7
and 10, by about 0.255 and 0.084 respectively. The other eight logged root
values remain consistent with the strict brackets after log rounding.
Hardware, concurrent local checks and implementation differ from the census;
these checks do not establish a performance ratio against it. The initial
whole-model arithmetic guard prevented strict closure; the per-operation
interval repair fixes that numerical floor and the long-row known-optimum
unit test covers strict closure.
