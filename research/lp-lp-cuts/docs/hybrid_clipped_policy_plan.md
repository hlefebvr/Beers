# Budget-lifted hybrid clipped-response screen

Status: source and pure analytic controls only. No numerical LP, native build,
solver capture or timing has been launched for this policy. The root agent
schedules the seven numerical LPs only after
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/high7-native-diagonal-policy-repeat-controller-complete.txt`
confirms completion of the native diagonal 63-log/54-preflight campaign, or
an explicitly coordinated idle interval. The script requires the completion
marker before entering its `--solve` path. A coordinated idle marker can be
passed with `--timing-completion` when root explicitly arranges that interval.

Clipped feasible responses are known and already described in
[primal_maximality_cuts.md](primal_maximality_cuts.md#node-box-clipping-alternative).
The experiment asks whether genuine global leader budgets can lift a small
hybrid clipped-response policy beyond the entire diagonal envelope at the
existing seven private points. It makes no novelty claim.

## Fixed policy and complete affine branches

Use the strictly detected positive packing follower and genuine leader domain

```
phi(a) = max{p'y : Fy <= b, 0 <= y <= a},
D = {a in [0,1]^n : Wa >= W1-B}.
```

For a fixed exactly feasible packing `0 <= q <= 1, Fq <= b`, choose at most
three coordinates `K`. Define

```
T_i(a) = min(a_i,q_i)     for i in K,
T_i(a) = q_i*a_i         otherwise.
```

Every coordinate satisfies `0 <= T_i(a) <= q_i` and `T_i(a) <= a_i` on the
unit box. Since `F >= 0`, this proves feasibility and `phi(a) >= p'T(a)`.
There are exactly `2^|K|` affine branches. Each selected coordinate contributes
either the saturated constant `p_i*q_i` or the unsaturated coefficient
`p_i*a_i`; every unselected coordinate contributes `p_i*q_i*a_i`. Consequently

```
p'T(a) = min_t [C_t + H_t'a].
```

All branches apply unrestricted over the genuine domain when constructing
a minorant. No branch can be omitted because it is inactive at the source
point. This is a feasible-response policy, not the actual-primal maximality
disjunction. It does not imply novelty or dominance over prior radial or
recourse families.

The unit-box chord alone collapses to the old diagonal policy. Genuine leader
budgets can nevertheless strengthen the affine minorant. Pure exact control:
`p=(1,1), F=(1,1), b=1, q=(1/2,1/2), x1+x2<=1/2` implies
`a1+a2>=3/2`. Clip both coordinates. All four affine branches have minimum
at least1 on the leader domain. At `a=(3/4,3/4)` the entire best diagonal
upper is `3/4`, so the constant minorant1 is strictly stronger by `1/4`.
Here the uniform floor is also1; the control establishes strictness beyond
the whole diagonal family, and makes no strictness claim beyond uniform.
The seven-case screen compares both families separately.

## Frozen data and deterministic selection

Use every record in `results/fresh-recourse-diagonal-screen.json`, with the
exact feasible `records[].diagonal.proof.q` already obtained for that point.
The stored `q` is fixed, not an LP variable. Recompute its feasibility and
the saved entire-diagonal primal/dual certificate from raw MPS/AUX data.
Retain its exact dual upper, including any nonzero primal/dual gap. Never
substitute a single feasible diagonal policy as the whole-family comparator.

Revalidate original hashes, names, unit-gate bijection, profit signs, leader
budgets and resource row/RHS pairings through the existing exact readers.
Match all canonical arrays to the saved native follower order. Verify the
full stored KKT column map and reconstruct exact availability as `1-x` from
original named leader values. The existing capture metadata and explicit
profile remain authoritative: **DECLARED PRIVATE BUILD+SD PROFILE; NOT
untouched facade equivalence**. These are private first native LP points,
not main root bounds. Tiny recorded point residuals are preserved; they are
guidance only and never a validity premise.

Compute exact scores

```
g_i = p_i * [min(a_i,q_i) - q_i*a_i].
```

Choose the three largest strictly positive scores, or all positive scores
when there are fewer. Exact ties use lexical follower names. No filename,
seed, prior cut outcome, prior receiver, later timing or measured violation
selects a coordinate. Every exact score, selected coordinate and original
name is frozen in the JSON plan. Very small positive scores remain eligible
under this rule. No score threshold will be tuned after seeing results.
When `K` is empty, keep the case, run no LP, and certify the fixed-q diagonal
fallback with zero multipliers.

## One robust LP and exact all-branch certificate

For each case solve at most one LP, with fixed `q,K`:

```
maximize beta + v'a_bar
0 <= v_i <= p_i; beta free
lambda_t >= 0, mu_t >= 0
v + W'lambda_t - mu_t <= H_t              for EVERY branch t
beta <= C_t + (W1-B)'lambda_t - 1'mu_t    for EVERY branch t.
```

The finite `v` box is a nonexhaustive guidance restriction. The numerical
status, objective, beta and mu values are not proof premises. Choose the
actual emitted binary64 `v` first; clamp finite multiplier guidance
nonnegative; then independently compute with `Fraction` arithmetic

```
ell_t = C_t + (W1-B)'lambda_t
        + sum_j min(0,H_tj-v_j-(W'lambda_t)_j),
beta_safe = min_t ell_t.
```

Require every one of the expected `2^|K|` terms. This proves
`phi(a) >= beta_safe + v'a` for all genuine leader-feasible availabilities.
A negative intercept is retained. Fixed-q and bounded-v restrictions mean
a null screen does not reject all clipped-response or affine policies.

Use the existing hash-bound affine mapper unchanged. Publish

```
p'y + sum_i v_i*x_partner(i) >= beta_safe + sum_i v_i.
```

The exact same stored binary64 `v` appears in the original coefficients and
availability substitution. Raw positive profit coefficients must be exactly
representable. Accumulate the RHS exactly and round down. Compensate every
omitted tiny positive coefficient using its genuine unit upper bound.
Evaluate emitted-row demand and violation from the original named point,
including binary representation, RHS rounding and omission weakening.

## Budgets, retention and interpretation

At most **seven LPs total, one per case**, run sequentially with one solver,
BLAS and OpenMP thread. Each LP gets at most1s including its setup and200000
simplex iterations. Each case gets10s including validation, setup, LP,
certificate and row mapping. Initial reads/imports are charged to the first
case. Stop starting LPs when the case allowance is exhausted. Actual elapsed
times and overruns remain in the output; Python and C-extension return and
artifact writing cannot provide a hard real-time guarantee.

Keep every inactive, negative, time-limited, no-guidance, unattempted and
refused case. No retry, replacement coordinate, q optimization, additional
LP, native point or native build follows an outcome. Report exact published
required profit, violation, normalization, all-term coverage, LP status/time
and both comparisons:

- Stored exact dual upper for the **entire** feasible diagonal family at the
  same original stored private point.
- Inherited uniform floor interval from `high7_global_menu/analysis.json`,
  checked against its producer log and widened by one last printed decimal
  unit. This rounded inherited comparator is not a new exact uniform proof.

Use a fixed `1e-6` reporting threshold in addition to exact signs. Private
point separation and demand above these comparators establish neither a
main-root bound gain, a full KKT nonimplication witness nor runtime value.
The earlier negative diagonal/pair/aggregate timing families and the slack
CGLP holdout failures remain relevant; this script changes none of their
sources or records. It also makes no claim of superiority over the earlier
exchange-recourse affine rows.

## Controls and reproduction

`prototype_hybrid_clipped_policy.py --self-test` uses only the standard
library and zero LPs. Controls prove the two-item diagonal strictness, show
that removing the budget destroys that constant certificate, enumerate a
four-item genuine hybrid with a coordinate outsideK, check lexical ties,
reversed gate maps and tiny-coefficient compensation, and reject stale beta,
changed emitted RHS, infeasible q, omitted branches, changed/duplicateK,
nonbinary v and v above profit. Negative multiplier guidance is safely
clamped rather than accepted as feasible dual guidance.

The machine-readable frozen plan and ready manifest are
`results/hybrid-clipped-policy-plan.json` and
`results/hybrid-clipped-policy-ready.json`. The manifest binds the new script,
all reused math/readers, source data, selected q/K records and plan hash.
`results/hybrid-clipped-policy-analytic.json` stores the exact pure controls.
Preparation reread and exact binding of the seven raw models took0.69s while
the native diagonal campaign was active; no LP or build was run. That brief
scan is retained as timing provenance rather than silently omitted.

After root confirms the native timing marker:

```
python3 research/lp-lp-cuts/scripts/prototype_hybrid_clipped_policy.py --solve
python3 -S research/lp-lp-cuts/scripts/prototype_hybrid_clipped_policy.py \
 --replay research/lp-lp-cuts/results/hybrid-clipped-policy-screen.json
```

Replay rebinds the original inputs, reconstructs every term and publication,
and performs zero LPs. No numerical screen has been executed at this source
checkpoint.
