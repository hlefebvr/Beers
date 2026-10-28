# Native-guided diagonal policy control

This default-off control tests whether one or a few cheap diagonal policy
rows help at the actual native first LP points. The diagonal policy is a
known feasible-response construction, not a new mathematical cut family.
The earlier 32-round plain-KKT policy/pair closure was negative on another
cohort; see the [measured negative](../../../highs/bilevel/docs/measured_negatives.md#packing-response-root-screen-2026-10-23).
Fresh-point separation and old closure results do not establish runtime value.

For packing follower profit `p>0`, nonnegative resources `F`, positive
capacities `b` and unit gates `0<=y<=a=1-x_partner`, any represented policy
`0<=q<=1,Fq<=b` gives the feasible response `q*a` for every allowed leader.
Thus every follower optimum satisfies `p'y>=sum p_i*q_i*a_i`. Leader
budgets need not enter this certificate. With independently rounded
`0<=c_i<=p_i*q_i`, the original-space row is

```
p'y + sum c_i*x_partner(i) >= sum c_i.
```

The same represented `c_i` occurs in its coefficient and RHS constant. The
RHS sum rounds down. Tiny positive `c_i` is omitted on both sides, which is
equivalent to zeroing an item of the policy. If a target matrix threshold
would omit a positive `p_i*y_i` coefficient, subtract `p_i` from the RHS
using the genuine unit upper bound supplied by the verified raw gate.
Both transformations weaken a valid row. Publication requires a positive
outward-enclosed violation at the supplied original-space point.

`certify_policy` treats finite nonnegative candidate policies as guidance.
It computes upward-enclosed resource loads, chooses a common downward
scale enforcing both unit and resource bounds, rounds scaled coordinates
down, and independently rechecks all represented loads. Coefficients are
rounded down from the certified `p_i*q_i`. Product underflow may safely
zero a coefficient; nonfinite arithmetic refuses. No LP status, objective
bound, marginal or cached valid field enters the proof. Arithmetic must be
IEEE round-to-nearest with no fast-math assumptions.

The root producer first uses the shared strict raw/built/actual-KKT binder.
It detects canonical follower item order, resource coefficients/capacities,
leader gate partners and continuous leader unit boxes, refusing stale
bindings or MIP-LP. It requires the native HiGHS backend and serial auxiliary
scheduler. A bounded packing LP maximizes `sum p_i*a_i*q_i` over the original
packing polytope at each actual native FIRST availability. Its primal
solution is only guidance for the independent arithmetic certificate.

`HBS_NATIVE_DIAGONAL_POLICY_CUTS` defaults off;
`HBS_NATIVE_DIAGONAL_POLICY_MAXROWS` accepts0..3 and defaults1. Zero rows
returns before binding/probing/LP/mutation. Native captures, LP model setup,
repair and delivery share10s. There are at most3 direct LPs, at most3 rows,
at most4 native captures, at most200k direct simplex iterations and at most
1s per policy LP. Native iteration/time/status counters remain separate
from the direct LP cap. A final capture reports the changed auxiliary bound
when allowance remains; it is not a main rootdone observation.

The producer appends only original-primal rows. It leaves columns, variable
types, complementarity annotations, incumbent candidates, branching and
plunging unchanged. It runs in its own charged preparation phase. The old
packing strategy path and its controls are untouched.

`Stats` retains canonical raw `Data` and at most3 `PublishedCut` payloads:
independently feasible represented `q`, represented `c`, original column
indices/coefficient values, and final lower bound. These permit later exact
rational replay against hash-checked raw data; this change adds no dumping
side effect or production export flag.

Written validation instruments include pure feasibility/repair/refusal and
underflow controls, non-nearest rounding refusal with full environment
restoration, default-off/zero allowance cases, stale binding refusal,
reversed gate/asymmetric budget mapping, unchanged type/annotation checks,
one explicit positive publisher, actual backend tiny-availability omission
and tiny-follower-profit compensation, and a grid of independently known
follower optima. The native producer test requires actual publication and
a stronger final FIRST objective: one row changes0 to0.42857142857142849;
the few-row arm adds2 within3 attempts and reaches0.52941176470588203.
Both arms retain the identical first row. These are tiny mechanism checks,
not evidence of runtime value. The end-to-end radial example fires the gate
but legitimately publishes0 rows (violation−0.05); LP0/LP1 and MIP-LP refusal
all pass.

Release CMake configuration/build with `-j3` and all4 focused cases pass.
The first focused invocation preceded completion of the new unit binary:
its three end-to-end cases passed and the unit was NotRun; the failed log is
retained. The completed rebuild and subsequent focused run pass. Validation
records are in `../results/native_diagonal_validation/`. At source commit
`e1c1dd899`, all232 bilevel tests,116 selected ordinary HiGHS cases with
2071 assertions, and CAPI pass. After registering the separate pure quantitative
recourse primitive, combined source commit `d34a68805` passes5 focused cases,
all233 bilevel tests, the same116 ordinary cases/2071 assertions, and CAPI.
The actual seven-case mechanism and runtime
validation remain pending. Source preparation occurred during the frozen holdout;
validation began after it completed. No timing campaign was launched here.
