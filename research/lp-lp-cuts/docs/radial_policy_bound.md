# Radial follower-policy objective bound

This is a whole-problem objective lower bound, not an alternative-follower
feasibility certificate. It is derived from an explicit follower-feasible
policy and standard linear-fractional programming. No novelty claim is made.
The [Charnes–Cooper transform](https://onlinelibrary.wiley.com/doi/10.1002/nav.3800090303)
is standard (Charnes and Cooper, 1962). The screening LPs select multipliers;
exact finite-box residual certificates establish the recorded bounds.

## Policy and valid global lower bound

Use the strict packing class from `multiresource_price_candidates.md`:
leader `0<=x<=1`, `Wx<=A`; follower `Fy<=b`, `0<=y<=1-x`; nonnegative
packing data and positive profits/capacities. Set availability `a=1-x` and
`c=W*1-A`, so the leader availability domain is
`D={a in [0,1]^n: Wa>=c}`. For every feasible leader define

```
rho(a) = max(1, max_s (F_s a)/b_s)
y(a) = a/rho(a).
```

Then `0<=y(a)<=a` and `Fy(a)<=b` directly. Consequently the follower
value is at least `p*a/rho(a)`, pointwise. Since all numerators are
nonnegative, this policy value equals the minimum of `p*a` and the resource
fractions `b_s*p*a/(F_s*a)`. Interchanging two minimizations gives

```
OPT >= L_radial = min( min_{a in D} p*a,
                      min_s min_{a in D} b_s*p*a/(F_s*a) ).
```

No follower row is dropped or aggregated as an outer maximization relaxation.
The leader rows enter the global minimization of an already feasible policy.
The policy can be weak: the screen below leaves 10–15% gaps on eleven models.
Its dimension dependence is only one LP per follower resource, rather than
exponential price-space partitioning.

## Exact LP formulation and finite bounds

For positive full-support `F_s`, the denominator is positive whenever
`a!=0`. If all `c_j<=0`, the leader can choose `x=1`, and the supported
zero-sum model has optimum zero; no stronger row is needed. Otherwise choose
any leader row `j` with `c_j>0`. `Wa>=c` excludes `a=0` and proves

```
F_s*a >= c_j / max_i(W_ji/F_si).
```

With `t=b_s/(F_s*a)` and `v=t*a`, resource term `s` is exactly

```
minimize p*v
subject to F_s*v = b_s,
           -W*v + c*t <= 0,
           v_i - t <= 0      for all i,
           v>=0, t>=0.
```

The valid finite cap

```
T_s = min_{j:c_j>0} b_s*max_i(W_ji/F_si)/c_j
```

permits `0<=v_i,t<=T_s`. Every genuine availability maps into this box.
Conversely every feasible transformed point has `t>0` since `F_s*v=b_s>0`
and `v<=t`; then `a=v/t` lies in `D` and has the stated objective.
The availability term is simply `min p*a` with `-Wa<=-c`, `a in [0,1]`.
All resource terms and the availability term must be covered before taking
the global minimum. An unfinished list is not a valid lower certificate.
A safe fallback for an unsolved resource term is
`b_s*min_i(p_i/F_si)`, rounded downward; a failed availability term can
always fall back to zero.

## Certificate from arbitrary signed multipliers

For the transformed LP choose arbitrary `alpha_j<=0`, `beta_i<=0`, and
free `gamma`, corresponding respectively to its leader inequalities,
`v_i-t<=0` rows, and resource equality. Define

```
R_i = p_i + sum_j W_ji*alpha_j - beta_i - F_si*gamma,
R_t = -sum_j c_j*alpha_j + sum_i beta_i.
```

Then a valid lower certificate is

```
b_s*gamma + T_s*(sum_i min(0,R_i) + min(0,R_t)).
```

This is the Lagrangian lower bound after minimizing every residual over its
finite column box. It needs no dual feasibility assumption and does not
use an LP objective as a certificate. The availability term certificate is

```
sum_j (-c_j)*alpha_j + sum_i min(0,p_i+sum_j W_ji*alpha_j).
```

Clamp wrong-sign approximate multipliers to zero. The research prototype
rounds selected multipliers to denominator `2^40` and recomputes the whole
expression with Python integers/Fractions. Raw screened data are integer.
In native general-double code, use outward operations throughout: compute
`c` downward to relax the leader inequality, derive `T_s` upward from that
positive lower `c`, and use the existing finite-box residual interval guard.
Any coefficient representation that can strengthen a row needs compensation.
Positive full support is essential for this simple cap; zero coefficients
require a separate denominator positivity proof or refusal.

## Strict example beyond fixed diagonal policies

Let profits be `(1,1)`, leader budget `x0+x1<=1`, and follower resources
`2y0+2y1<=2`, `4y0+2y1<=3`, with unit gates. Both resource rows are
nonredundant. The optimum is `3/4`, attained at `x=(0,1)`, `y=(3/4,0)`.
For every leader availability `a0+a1>=1`, the radial availability term is
at least `1`; the first resource fraction equals `1`; and the second is
`3(a0+a1)/(4a0+2a1)>=3/4`. Thus the radial bound is exact.

A fixed diagonal follower policy `y_i=q_i*a_i` feasible on the raw unit
box must satisfy `q0+q1<=1`, `4q0+2q1<=3`. Its worst leader value is
`min(q0,q1)<=1/2`; equality is achieved by `q=(1/2,1/2)`. Therefore even
the best single fixed diagonal policy has bound `1/2`, strictly below the
radial bound `3/4`. This does not claim separation from every possible
piecewise policy or from a joint closure of several policies.

## All-twelve diagnostic screen

All twelve remaining higher-resource models were selected structurally:
six five-resource, five fifteen-resource and one twenty-nine-resource model.
All terms were solved and exactly certified. Total prototype elapsed was
1.360 seconds. This includes a loaded Python/SciPy research
implementation and is not a native comparative runtime claim. The upper
values are stored independent feasible incumbents; printed precision limits
the near-zero gap comparison on the twenty-nine-resource case.

| Instance | Resources | Certified radial lower | Known feasible upper | Gap (%) |
|---|---:|---:|---:|---:|
| OR10x250-0.50_1.dat-50 | 5 | 63939.813370 | 71356.973613 | 10.394443 |
| OR10x250-0.50_2.dat-50 | 5 | 61319.466919 | 68628.956467 | 10.650737 |
| OR10x500-0.50_10.dat-50 | 5 | 126504.603996 | 142531.416278 | 11.244407 |
| OR10x500-0.50_2.dat-50 | 5 | 123009.291069 | 138224.045188 | 11.007314 |
| OR10x500-0.50_8.dat-50 | 5 | 122447.752360 | 138248.882292 | 11.429481 |
| OR10x500-0.50_9.dat-50 | 5 | 119276.825106 | 134645.928015 | 11.414458 |
| OR30x100-0.50_10.dat-50 | 15 | 23670.896233 | 26734.761527 | 11.460230 |
| OR30x100-0.50_5.dat-50 | 15 | 24048.245756 | 27393.436958 | 12.211652 |
| OR30x100-0.50_6.dat-50 | 15 | 22991.093323 | 26443.002066 | 13.054148 |
| OR30x100-0.50_7.dat-50 | 15 | 23376.249168 | 27127.102853 | 13.826960 |
| OR30x100-0.50_9.dat-50 | 15 | 23555.517826 | 27632.576909 | 14.754538 |
| OR30x500-0.50_5.dat-0 | 29 | 106655.489146 | 106655.489146 | 0.000000 |

The twenty-nine-resource lower `106655.48914616488` matches the known
incumbent to its printed precision. That is the first native target.
The other eleven lower bounds are materially below their known optima,
but may still be useful as cheap root rows; only matched native timings
can establish that. No performance conclusion is drawn from the LP screen.

Artifacts: [exact certificates](../results/radial_policy/screen.json),
[membership](../results/radial_policy/subset.txt),
[prototype](../scripts/prototype_radial_policy.py), and
[no-LP exact replay](../scripts/replay_radial_policy.py). The latter
replayed all stored certificates against raw hashes successfully.

Reproduce from the solver worktree with explicit campaign paths:

```bash
python3 research/lp-lp-cuts/scripts/prototype_radial_policy.py \
  --instances-file research/lp-lp-cuts/results/radial_policy/subset.txt \
  --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or-high14 \
  --references-json /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or35-reference-intervals.json \
  --prior-json research/lp-lp-cuts/results/or35_census/analysis.json \
  --output /tmp/radial-policy-screen.json --seconds 60
python3 research/lp-lp-cuts/scripts/replay_radial_policy.py \
  --screen research/lp-lp-cuts/results/radial_policy/screen.json \
  --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or-high14
```
