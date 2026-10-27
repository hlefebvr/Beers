# Exact affine strictness beyond the entire diagonal envelope

All four previously unresolved old affine rows now have independently checked
**exact primal witnesses** satisfying the entire globally feasible diagonal
policy family plus the inherited uniform floor. Each witness violates the
actual published affine row and has an explicit improving feasible follower
response. No new LP was run: the construction reuses the four already saved
resource-price vectors and the certified fixed recourse policies.

The independent script is
[`certify_affine_diagonal_witnesses.py`](../scripts/certify_affine_diagonal_witnesses.py).
The artifact is
[`old-four-affine-diagonal-primal-witnesses.json`](../results/old-four-affine-diagonal-primal-witnesses.json).
It retains complete exact original named primal coordinates, repaired
availability, both feasible follower vectors, resource slacks, the diagonal
upper certificate and the actual affine violation. Every failed witness would
be retained as a refusal; all four pass.

| Case | Old stage | Receiver | Published affine violation after exact repair |
| --- | --- | --- | ---: |
| OR `_10` | first, origin originally unasserted | `y53` | 38.9295672 |
| OR `_10` | end before deferred | `y53` | 4.9476109 |
| OR `_10` | end before deferred | `y48` | 41.6977839 |
| OR `_7` | end before deferred | `y0` | 9.9327248 |

The same independent construction also passes the two positive fresh private
profile cases: OR `_10`/`y53`, violation 38.9295672; `pb6`/`y10`, violation
5.2542911. These are saved separately in
[`fresh-affine-diagonal-primal-independent-witnesses.json`](../results/fresh-affine-diagonal-primal-independent-witnesses.json).
The OR fresh vector is identical to the old first vector, now with exact
native first-event provenance under the declared private build+SD profile.

These are statements about **primal geometry and cut-family strictness**.
They do not prove a feasible extension to every dual/slack variable and other
row of the complete current KKT relaxation. They do not compare all existing
cut families, prove novelty, demonstrate a changed current root bound, or
establish runtime value. The holdout timing remains a separate experiment.

## Entire diagonal envelope

Use genuine raw follower data `p>0`, `F>=0`, `b>0`, the global unit availability
box, and the genuine leader domain `A={0<=a<=1, Wa>=c}`, `c=W1-B`. The entire
fixed diagonal family has envelope

```
psi(a) = max { sum_i p_i*a_i*q_i : Fq<=b, 0<=q<=1 }
       = min { b'lambda+sum_i t_i :
               F'lambda+t >= p*a, lambda>=0, t>=0 }.
```

For **any** nonnegative resource-price vector lambda, weak duality gives the
exact upper certificate

```
U(a,lambda) = b'lambda
             + sum_i max(0, p_i*a_i - sum_r F_ri*lambda_r)
           >= psi(a).
```

It simultaneously covers every globally feasible fixed diagonal policy. It
needs no numerical optimal status, dual-link residual or candidate dual
objective. All represented arithmetic in the witness script uses `Fraction`.

## Why the tiny old-point errors cannot invalidate the witnesses

Some saved binary64 leader points have tiny budget or box residuals. They
are guidance only. Let `a0` be their componentwise clipping to the unit box.
Repair along the segment to the globally feasible all-ones point:

```
theta = max(0, max_{r: W_r*a0<c_r}
                     (c_r-W_r*a0)/(W_r*1-W_r*a0)),
a = a0 + theta*(1-a0).
```

If a row is deficient, its denominator is positive. Since `B>=0`, `c<=W1`,
the ratio is at most one. Every W row is nonnegative, so the same theta
repairs them all. The script verifies all exact leader rows afterward. It
then recomputes U and the affine demand at this **repaired** availability;
it never reuses an old U after moving a. Strict gaps remain positive on all
four cases.

The raw original MPS/AUX, gate maps, coefficients and paired row/RHS data are
revalidated through the independent input/proof audit. Each selected row and
its fixed policy are matched exactly to the frozen original affine-screen
record. No newly selected receiver or optimized point is introduced.

## Explicit primal false point without a second LP

Write the actual published original row, after all binary rounding and tiny
compensation, as

```
p'y + w'x >= ell,
demand(a) = beta_eff + w'a,  beta_eff=ell-sum_i w_i.
```

The script checks that all follower coefficients are the genuine raw p,
that retained w weakens the independently certified represented minorant,
and that the original partner map is used. The inherited scalar floor is
handled conservatively using the **upper** end of its saved decimal logging
interval. Set

```
z = max(U(a,lambda), inherited_uniform_interval_upper).
```

Each saved donor-free recourse policy provides a feasible response directly:
start `Y=q*a`, with `q_i=0`, and fill receiver i by

```
step = min(a_i, min_{r:F_ri>0} (b_r-F_r*(q*a))/F_ri),
Y_i += step.
```

The script independently recomputes every branch certificate and checks that
this exact response is feasible and `p'Y>=demand(a)>z`. There is therefore no
need for the proposed extra follower LP. Scale inward:

```
y_false = (z/(p'Y))*Y,     x_partner(i)=1-a_i.
```

All genuine follower rows have nonnegative coefficients, so scaling down
preserves them, the gates, and the nonnegative boxes. Exact verification
checks the resulting named original primal point against all raw leader and
follower constraints. Its profit is exactly z. Hence, at this ONE point,

* `p'y_false=z>=U>=psi(a)`: every diagonal policy row holds simultaneously;
* `p'y_false` satisfies the inherited uniform floor;
* the published affine violation is `demand(a)-z>0`;
* Y is an explicit strictly better feasible follower response, so this primal
  point is not bilevel feasible.

The construction is stronger than reporting two different demand numbers at
an approximately feasible saved leader point. It supplies a genuine feasible
primal witness for non-implication by the entire diagonal closure plus that
scalar uniform row. The inherited uniform producer remains a trusted prior
certificate; its six-significant-digit printout is not relabelled an exact
branch proof.

## Optional bounded implication LP: theorem and exact lower repair

The requested general implication test is mathematically sound but is no
longer needed to settle these four cuts. For a fixed represented row
`p'y>=beta+v'a`, solve the single LP

```
minimize b'lambda + sum_i t_i - v'a - beta
subject to Wa>=c,
           F'lambda+t-p*a>=0,
           0<=a<=1, lambda>=0, t>=0.
```

Minimizing jointly over a and the policy-dual variables is exactly
`min_{a in A}(psi(a)-beta-v'a)`. A certified nonnegative lower bound proves
implication by the whole diagonal envelope. An exact feasible dual-price
candidate with objective negative gives an availability where the affine
requirement exceeds the entire envelope; it can be turned into the primal
witness above when enough feasible follower profit is certified.

The suggested finite boxes are valid without losing an optimum:

```
0<=lambda_r<=M_r=max_{i:F_ri>0}(p_i/F_ri),
0<=t_i<=p_i.
```

Take `M_r=0` for an empty resource row. If `lambda_r>M_r`, reduce just that
component to M_r. For every item with positive F_ri, the resulting term
`F_ri*M_r>=p_i>=p_i*a_i`; all other resource-price contributions are
nonnegative. Its residual remains nonpositive, so the existing nonnegative
t still satisfies that item's dual row. Items with F_ri=0 are unaffected.
The objective decreases because b_r>0. Apply this argument sequentially to
all rows. Finally replace each t_i by its positive residual, which is at most
p_i. This proves the finite-box restriction, including degeneracy and empty
rows. The witness script clamps saved prices to these bounds and explicitly
checks that U does not increase.

For an optional numerical solve, a finite-box Lagrangian certificate avoids
trusting solver optimality or equality residuals. Let eta>=0 multiply Wa>=c
and nu>=0 multiply `F'lambda+t-p*a>=0`. For arbitrary such represented
multipliers a valid exact lower bound is

```
-beta + c'eta
+ sum_i min(0, -v_i-(W'eta)_i+p_i*nu_i)
+ sum_r M_r*min(0, b_r-sum_i F_ri*nu_i)
+ sum_i p_i*min(0, 1-nu_i).
```

The pure `implication_lower` helper implements precisely this formula with
exact rational arithmetic. If guidance eta or nu contains negative values,
clamping to nonnegative still gives a valid lower certificate. A negative
lower certificate is inconclusive; it is not a witness. A candidate a must
be repaired and U recomputed as above before a negative gap can be claimed.

For n=100 and 15 follower resources / 15 leader budgets, this LP has 215
variables and 115 inequality rows before bounds. No optimizer-backed version
was executed or is queued for these four already-settled cases. If scheduled
for a different frozen set later, use at most one solve per cut, thread one,
10 seconds including setup and exact certification, retain all zeros and
refusals, and never run during another timing campaign.

## Zero-LP correctness controls

`--self-test` exercises an exact analytic primal false point: p=(3,1),
F=(1,1), b=1, a=(1/2,1), leader `a0+a1>=3/2`, affine floor2. The complete
diagonal upper is3/2, the inherited uniform floor is5/3, and the constructed
false point has profit5/3 and affine violation1/3. The saved feasible response
has profit2. A separate control forces nonzero leader interpolation, another
checks the price clamp, and deliberately poisoned leader/follower points are
rejected. Pure checks and actual four-case construction pass; no LP, build,
production edit or commit was performed for this review.

Reproduce the witnesses without optimization from the solver worktree:

```
python3 -S research/lp-lp-cuts/scripts/certify_affine_diagonal_witnesses.py --self-test
python3 -S research/lp-lp-cuts/scripts/certify_affine_diagonal_witnesses.py \
  --output research/lp-lp-cuts/results/old-four-affine-diagonal-primal-witnesses.json
python3 -S research/lp-lp-cuts/scripts/certify_affine_diagonal_witnesses.py \
  --fresh-input research/lp-lp-cuts/results/fresh-recourse-diagonal-screen.json \
  --output research/lp-lp-cuts/results/fresh-affine-diagonal-primal-independent-witnesses.json
```
