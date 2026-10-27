# Independent review of the saved recourse-policy screens

The actual 21 constant-policy and 30 affine-policy certificates pass an
independent exact replay. No sign, branch-coverage, original-variable mapping,
or numerical-publication blocker was found for these saved outputs. This is
research evidence; no new root-bound or runtime improvement has been measured.

The reviewer script is
[`audit_exchange_recourse_affine.py`](../scripts/audit_exchange_recourse_affine.py).
Its saved evidence is
[`exchange-recourse-independent-audit.json`](../results/exchange-recourse-independent-audit.json).
It imports neither recourse producer, certificate repair, nor row mapper. It
uses the existing exact MPS/AUX lexer and structural admission verifier, then
independently derives every donor-free policy branch, recomputes the rational
certificate and actual published row, and verifies every saved evaluation.

Run from the solver worktree; this command does not import a solver or run an LP:

```
python3 -S research/lp-lp-cuts/scripts/audit_exchange_recourse_affine.py \
  --output research/lp-lp-cuts/results/exchange-recourse-independent-audit.json
```

## What the actual results establish

All 30 published affine rows separate their old saved observation. Their
required follower profits, evaluated at those observations' original leader
coordinates, range from 31,256.24 to 34,066.45. Their violations range from
13,400.65 to 15,784.48.

Every one of these 30 required profits is also above the **upper end** of the
inherited uniform-floor logging interval. The intervals across these five OR15
cases are approximately 22,991 to 24,048. This comparison uses the actual
published row after binary rounding and tiny-term compensation. It does not
merely compare an unrounded master objective against the old follower profit.
Consequently the affine demands contain pointwise strength beyond the scalar
uniform floor at these old leader coordinates. Raising only follower profit to
the inherited scalar floor at the same leader would still leave those demands
unsatisfied.

That is not a current-root result. The five first observations are explicitly
`kRoot-kFirst-native-origin-unasserted`, and the other five are old
`kRootDone-before-deferred` observations. They came from the older `1648714b4`
private-library collector, before current native CGLP work. The uniform
comparison comes from a separate inherited producer log. Its six-significant-
digit interval is retained; this audit does not pretend that the interval is a
fresh exact branch certificate or the currently installed root objective bound.
The points cannot establish that any cut violates a new native root point,
improves its LP bound, changes branching beneficially, or improves runtime.

The constant-policy screen remains weaker on every OR15 case:

| Instance suffix | Best certified constant floor | Inherited uniform interval upper | Ratio |
| --- | ---: | ---: | ---: |
| `_10` | 18,042.6180 | 23,671.0 | 0.7622 |
| `_5` | 18,645.4358 | 24,048.3 | 0.7753 |
| `_6` | 17,849.4839 | 22,991.2 | 0.7764 |
| `_7` | 18,150.9574 | 23,376.3 | 0.7765 |
| `_9` | 18,480.1370 | 23,555.6 | 0.7845 |
| `pb6` | 551.3852 | 278.156 | 1.9823 |
| `sento1` | 892.6052 | 528.149 | 1.6901 |

The two imkp gains are over the inherited uniform floor. They are not an
attribution against existing stronger root geometry, SD-derived bounds, or
complete solver performance. The affine screen contains only the five OR15
cases; it says nothing about affine separation on imkp.

## Most published affine rows are already diagonal-policy consequences

Exactly **26/30** published rows are globally implied by one explicitly
constructed feasible diagonal-policy row. This is an exact certificate of
implication for each actual published row, not approximate coefficient
similarity. It materially limits the novelty of the positive old-point
separation observations.

Write a published row as `p'y + w'x >= ell`, using its retained nonnegative
leader coefficients `w`. Set `q_j=w_j/p_j` and

```
R = max(1, max_s F_s q / b_s),
q_diag = q / R,
beta_eff = ell - sum_j w_j.
```

The replay checks `0<=q_diag<=1` and every original resource inequality.
The old feasible diagonal policy supplies the global row
`p'y >= (w/R)'a`. For every `a` in the entire unit box,

```
(beta_eff + w'a) - (w/R)'a
    <= beta_eff + (1-1/R)*sum_j w_j.
```

If the right side is nonpositive, this diagonal row implies the published
affine row throughout the genuine global leader domain. This succeeds exactly
on 26 rows, including compensation and represented binary RHS. All saved
exact intercepts are nonpositive.

The four remaining rows fail this *particular* diagonal comparator:

| Case | Old stage | Receiver | Affine excess over that comparator at the old point |
| --- | --- | --- | ---: |
| `_10` | first, exact origin unasserted | `y53` | 201.1179 |
| `_10` | end before deferred | `y53` | 121.7696 |
| `_10` | end before deferred | `y48` | 220.1269 |
| `_7` | end before deferred | `y0` | 197.3320 |

These four rows have not been proved stronger than the **best** diagonal policy
at their point, or stronger than all diagonal rows combined. Failure of one
constructed comparator is not a separation theorem for the full family. The
26 implications are mathematical comparisons against feasible diagonal rows;
they do not claim the exact conservative native rounding of a newly emitted
old-family row has itself been replayed or timed.

## Independent soundness and mapping checks

For each donor-free receiver `i`, the script derives the completed feasible
policy directly. With `q_i=0`, its branch functions are

```
cap:       p_i*a_i + sum_{j!=i} p_j*q_j*a_j,
resource:  p_i*b_s/F_si + sum_j (p_j-p_i*F_sj/F_si)*q_j*a_j
           for EVERY s with F_si>0.
```

Every proof's effective `q` satisfies the original full-resource inequalities
and unit box exactly. A strictly positive resource branch is never omitted.
For each branch `C+h'a`, arbitrary nonnegative rational lambda gives

```
C + (W1-B)'lambda
  + sum_j min(0, h_j-v_j-(W'lambda)_j)
```

as a lower bound on `C+(h-v)'a` over `Wa>=W1-B`, `0<=a<=1`.
The minimum across **all** branches is therefore a sound global intercept
`beta`; no LP status, link feasibility, candidate beta or upper-box multiplier
is a premise. Exact replay checks all branch values and residuals. Maximizing
`beta+v'a_bar` uses the correct signs for a supporting affine minorant.

The actual binary64 `v` is selected first and certified as represented, with
`0<=v<=p`. Substitution `a_j=1-x_partner(j)` then gives

```
p'y + sum_j v_j*x_partner(j) >= beta + sum_j v_j.
```

The replay checks that the SAME `v` appears in the original row and RHS, all
original p coefficients are exactly representable, dropped positive tiny
terms receive genuine unit-box compensation, and the final RHS is rounded
down. Raw MPS/AUX names, gate bijection, follower profits, named resource
coefficient/RHS pairs and leader budgets are checked in the saved item order.
Saved availability is reconstructed as the exact rational `1-original_x`,
rather than trusting a separately rounded saved availability. The raw reader
and strict admission verifier remain shared trusted input components; the
recourse proof algebra and mapping replay are independent.

`q` is globally fixed after optimization even when it was chosen using one
old point. The global certificate uses the original complete leader domain.
There is no current-node bound imported into a claimed global row. This
argument requires the continuous packing follower, genuine unit gates and
raw full-resource conditions already verified here. It is not a certificate
for the integer follower or a reduced-resource unconditional floor.

## Current native-point diagnostic, before further comparisons

The existing research collector is
[`capture_root_joint.cpp`](../scripts/capture_root_joint.cpp), documented in
[`primal_maximality_cuts.md`](primal_maximality_cuts.md#full-driver-joint-observer-source).
It preserves the ordinary full solver pipeline, but installs its native hook
from a public root heuristic. That first public observation cannot prove its
exact native call site, which is why its first-stage label is qualified.
Later native `kRootDone` observations are exact events. Reusing this source
unchanged would produce fresh observations but would not fix the first-stage
qualification.

For a direct research-only native first-LP probe, the already available
`resource_core_price_floor::capture_native_first_lp(Highs&, cap)` is the safer
reusable mechanism. It clones a supplied current KKT model, uses the native
first-root event, and stops immediately before post-capture evaluation. The
result is in original KKT coordinates. A standalone test helper can export
`getLp().col_names_`, the complete `result.point`, and the strict raw detector's
profits, paired F/b rows and gate partners. No production dump flag is needed.
Keep the cloned target's declared parent/child cuts, objective, seed, options,
original-column snapshot and immutable library/source hashes with the record.
Refuse invalid or empty captures; do not relabel a plain LP point as native.

The helper is a **private native first-LP diagnostic**. It disables native
heuristics in the clone, caps requested work, and does not automatically run
all facade preparation. `HiGHSBilevelSolver::prepare()` is intentionally
private: do not assume a public two-phase API exists. A standalone harness
must explicitly construct the desired prepared target using existing public
KKT operations and document deviations, or use a narrowly coordinated test
seam to observe the actual facade event. It should not silently equate a
hand-built minimal KKT clone with the fully prepared current driver.

At the same fresh leader point, compare one cheap diagonal separation LP
`max p'(q*a_bar)` subject to `0<=q<=1,Fq<=b` against each affine master. The old
`packing_strategy_cuts` parent instead iterates up to 32 rounds on a continuous
KKT clone after clearing complementarity metadata. Both its guidance point
and its accumulated geometry therefore differ from a first native root LP.
A fixed small number of native-guided diagonal rows could behave differently;
old plain-clone closure negatives do not by themselves answer that question.
A pointwise certificate comparison and actual delivered root-bound check
should precede any timing claim. No such new LP or native diagnostic was run
for this review.
