# Follower-unboundedness rule in lower-level presolve

The check runs by default:

```sh
beers -i INSTANCE
```

Disable it with `--no-check-follower-unboundedness`. The explicit
`--check-follower-unboundedness` flag remains available; when both flags
are given, the last one wins. The C++ solver API also enables it by default;
`Options::check_follower_unboundedness(false)` disables it.

The rule is part of lower-level presolve, enabled by default, and supports
both `lp-lp` and the internal `mip-lp` (`BEERS_ALLOW_MIP_LP=1`): the follower
is continuous in either mode. `--follower-unboundedness-time-limit SECONDS`
sets its budget, default 1 second; with 0 the check runs without a
budget and reports "inconclusive" (the switch that skips it is
`bilevel_follower_unboundedness_check=off`). The budget covers scanning,
model construction, solving and certificate validation, and is limited by
the remaining overall `-t` budget, including instance loading. These are
cooperative deadlines, as in the underlying LP solver. The actual elapsed
check time is charged to preparation and deducted from the subsequent solve.
An unlimited or very large overall time limit supplied through the C++ API
saturates at the clock's maximum deadline; the auxiliary check still obeys
its own finite budget.

## Auxiliary problem and scope

[Beck, Ljubić and Schmidt, *Bilevel Optimization*, Theorem 4.6, printed
p. 64](https://yasminebeck.github.io/files/bilevel-optimization-cup.pdf#page=74)
tests for an improving follower recession direction. The repository stores
the follower objective in maximize convention (`dl = -original_sense * c`)
and normalizes inequalities to `Cx + Dy <= b`. The implemented LP is

```text
maximize  dl' r
subject to D_inequality r <= 0
           D_equality   r  = 0
           l_direction <= r <= u_direction.
```

The direction intervals use original follower bound finiteness under the
HiGHS infinity threshold:

| Original bounds | Direction interval |
| --- | --- |
| Finite lower and upper | `[0, 0]` |
| Finite lower only | `[0, 1]` |
| Finite upper only | `[-1, 0]` |
| Neither finite | `[-1, 1]` |

Upper-level presolve runs first, followed by lower-level presolve and then
KKT construction. `LLPresolve::run` owns the check and runs it before its
duality fixings, bound releases and row changes. Upper-level presolve changes
only leader bounds; it preserves the original follower bounds, `D`, `dl`
and follower row senses needed by this rule. That invariant must be preserved
if upper-level presolve is extended. The check reads `D`, `dl`,
original follower bounds and follower row senses. It excludes upper-level
rows, leader directions, follower RHS and artificial/shared bounds. Thus an
upper row bounding the shared feasible set does not hide follower
unboundedness. Leader-dependent RHS does not change this recession cone.
Nonlinear follower objectives make the check inconclusive.

Zero is always feasible. A feasible direction with `dl'r > 0` implies that
every feasible follower problem is unbounded, so no bilevel-feasible point
exists. This needs neither auxiliary optimality nor a shared-feasibility
LP. A zero auxiliary optimum only rules out improving recession directions;
it does not establish bilevel feasibility. The check is an early diagnostic:
KKT stationarity already excludes such directions in the existing pipeline.

## Cheap bypasses and conservative certificates

Before assembling `D` or creating an auxiliary solver, the routine checks:

1. All follower variables have two finite original bounds: only zero is
   possible.
2. The objective upper bound over the direction box is exactly zero. Each
   coordinate's best contribution is nonnegative; the implementation checks
   its sign directly, without a tolerance or a potentially overflowing sum.

The auxiliary LP uses silent simplex with presolve **on**, independently of
the main `--presolve` setting. Its thread setting matches the effective main
setting, including the last `--highs-option threads=...` override, so it does
not initialize the global scheduler with a conflicting count. Overrides are
validated even when the check exits before building the main model.
Continuation also uses that effective setting for strategy-value root LPs
(with `bilevel_strategy_value_cuts` on) and PADM setup.
With the node-LP engine (the default) the engine answers this LP: the cold route behind the LP presolve
([Model-build LPs](beers_lp.md#model-build-lps)); the certificate below
checks its direction exactly as it checks the solver object's.

Infeasibility requires a finite direction whose original direction bounds
hold exactly, whose original inequalities have nonpositive residuals, and
whose original equalities have zero residual. Error-free floating expansions
verify the dot-product signs for the original double coefficients and returned
double values. The objective must have an exactly positive sign and exceed a
conservative scale-aware margin. If the simplex direction fails validation,
one bounded repair attempt reconstructs small rational coordinates and
normalizes them to an exactly representable dyadic direction. For example,
`9*r1 = r2` can use `(1/16, 9/16)` instead of the rounded `(1/9, 1)`.
The repaired candidate must pass the same exact original-row validation;
rounding itself supplies no certificate. Unsupported arithmetic, overflow,
underflow uncertainty, approximate equality residuals and tiny objective
improvements cannot certify infeasibility. This deliberately loses some
valid approximate rays rather than adding a false infeasibility verdict.
Builds with `-ffast-math` or `-ffinite-math-only` refuse the rule before
examining infinity bounds or starting an auxiliary LP.

Timeouts, solver errors and uncertified solutions let the remaining follower
presolve rules continue while overall time remains. A validated positive
direction returns a terminal presolve outcome, reported as Infeasible with
the explicit recession reason and exit code 2, before KKT construction,
root cuts, heuristics or tree search. An exhausted overall
deadline returns Time limit and exit code 3. Both paths print a solving report,
zero nodes and preparation phase timings. The result and check cost appear
under `Bilevel Presolve -> Lower level -> Unboundedness`; its time is included
in lower-level presolve and total preparation. Only
`bilevel_follower_unboundedness_check=off` disables it: with
`bilevel_presolve_lower_level=off` the check still runs (the reductions do
not, and the report says so), since it reads only the original follower.

The cone is global and does not change down the tree, so this option runs once
and adds no node-level LPs or cuts. Its cost can exceed the KKT presolve time
on some instances, so it can be disabled for comparisons or tuning.

## Regression checks

`beers_unit_follower_unboundedness` covers direction intervals, global index
offsets, homogeneous inequality/equality rows, ignored upper rows and
leader-dependent RHS, cheap bypasses, tiny costs, dropped coefficients,
near-dependent equalities, arithmetic guards, expired budgets and large or
unlimited API time limits, including the solver API default, explicit opt-out
and ordinary continuation after a bypass.
Separate compiler-mode checks compile the actual routine with `-ffast-math`
and `-ffinite-math-only` and require an inconclusive result without an LP.
`beers_follower_unboundedness_cli` checks both objective senses and relaxation
modes, default-enabled behavior, explicit opt-out and last-wins flags,
early reports, timeouts, option validation
and thread overrides, including continuation after an auxiliary solve and
the lower-level presolve master gate. Continuation with conflicting
`-j` and `threads` overrides is checked with the rule enabled and disabled,
in both relaxation modes, against the known optimum. Integration checks
verify that upper-level presolve preserves the follower bounds, the recession rule
returns through lower-level presolve, and later follower reductions still run
after a cheap bypass.
