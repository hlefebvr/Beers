# Leader-budget RLT for the price-box relaxation

This is a standard reformulation-linearization (RLT) construction, applied
inside the whole-problem price-space lower-bound LP. No novelty is claimed.
It is not a follower-feasibility certificate: genuine leader budgets enter
only the global objective relaxation.

## Valid extended relaxation

Write the leader variables as `x in [0,1]`, `Wx<=A`, and the follower dual
resource prices in a covered box `L<=lambda<=U`. Introduce

```
v_ir = x_i * lambda_r.
```

Use all four McCormick inequalities:

```
v_ir >= L_r*x_i,
v_ir >= lambda_r - U_r*(1-x_i),
v_ir <= U_r*x_i,
v_ir <= lambda_r - L_r*(1-x_i).
```

For every leader budget `a` and resource price `r`, multiplying the genuine
leader slack by both nonnegative price slacks gives

```
sum_i W_ai*(v_ir-L_r*x_i) <= A_a*(lambda_r-L_r),
sum_i W_ai*(U_r*x_i-v_ir) <= A_a*(U_r-lambda_r).
```

These follow directly from `(A_a-W_a*x)*(lambda_r-L_r)>=0` and
`(A_a-W_a*x)*(U_r-lambda_r)>=0`. Keep both: one is not implied by the other.
The follower dual cap-price satisfies `q_i>=p_i-F_i'*lambda`; multiplying by
availability gives the valid item inequality

```
z_i >= p_i*(1-x_i) - sum_r F_ri*(lambda_r-v_ir).
```

Retain both existing compact item envelopes and the finite bounds
`0<=z_i<=p_i`. A true nonlinear price point lifts by `v_ir=x_i*lambda_r`,
so this only tightens a valid minimization relaxation. The resulting LP
still has finite columns; the existing outward residual-box dual repair can
certify its lower bound without trusting a floating-point objective or dual
feasibility. Price-box cover, pending-parent and interruption rules stay
unchanged. There are `n*k` new variables, about `3*n*k` nontrivial
McCormick rows at `L=0`, `2*leader_budgets*k` RLT rows, and `n` item rows.
This is 1500 new variables for the fifteen-resource 100-item cohort.

## Analytic strictness beyond individual bound tightening

Take two items, `p=(1,1)`, leader budget `x0+x1<=3/2`, follower resources

```
y0 + (1/4)y1 <= 1/2,
(1/4)y0 + y1 <= 1/2,
0<=y<=1-x.
```

Both resource rows are positive and nonredundant. The true optimum is
`1/2`. Indeed availability has `a0+a1>=1/2`, so a vector `0<=y<=a` with
`y0+y1=1/2` exists and satisfies both resources because every coefficient
is at most one. Equality is attained at `x=(1,1/2)`, `y=(0,1/2)`.
Use the price box `[0,1]^2`, which contains an optimal dual for every
relevant leader; clipping either coordinate at one cannot increase the
follower dual objective: clipping a coordinate above one loses at most
`(1/4)*availability` in the other item while saving `1/2` per price unit.
Individual leader upper bounds remain one, so
this example cannot be fixed merely by tightening individual `x` boxes.

The compact root LP has value `1/5`: at `x_i=3/4`, `lambda_i=1/5`, `z_i=0`
all compact inequalities hold and the objective is `1/5`. Conversely,
with `s=x0+x1`, `h=lambda0+lambda1`, `Z=z0+z1`, those inequalities imply
`Z>=2-s-(5/4)h>=1/2-(5/4)h`; minimizing `(1/2)h+Z`, `Z>=0`, proves the
same value.

The full leader-price RLT relaxation has value `1/3`, strictly stronger.
Let `D=v00+v11`, `E=v01+v10`. Summing the lower RLT budget inequalities
and using the McCormick upper bounds gives

```
D+E >= 2s-3+(3/2)h,
E <= h,
D,E >= 0.
```

The summed item rows give `Z>=2-s-(5/4)h+D+(1/4)E`. Therefore

```
Z >= 5/4-(1/2)s-(7/8)h,
Z >= s-1-(1/2)h.
```

Two-thirds of the first plus one-third of the second gives
`Z>=1/2-(3/4)h`. Together with `Z>=0`, the objective is at least `1/3`.
It is attained by `x_i=2/3`, `lambda_i=1/3`, diagonal products zero,
off-diagonal products `1/3`, and `z_i=0`. Thus the certified separation is
`compact=1/5 < RLT=1/3 < true=1/2`, without any tighter individual boxes.
The RLT relaxation remains a relaxation; this example does not assert it
closes every gap.

## Projected alternative without n*k columns in the main box LP

At a fixed compact LP point `(xbar,lambdabar)`, each resource's product
block is independent. Minimize `sum_i F_ri*v_ir` over that resource's
McCormick and leader-budget RLT constraints. Its right-hand sides are
affine in `(x,lambda_r)`, with `L,U,W,A` fixed. Any sign-correct dual gives
an affine lower plane `kappa_r(x,lambda_r)` for the product cost, after
finite-box residual repair. Consequently

```
sum_i z_i >= p'*(1-x) - sum_r lambda_r*sum_i F_ri
             + sum_r kappa_r(x,lambda_r)
```

is a valid projected objective cut. This allows a bounded cut loop in the
small compact LP instead of permanently adding all product columns. One
separation round costs `k` small LPs in `n` variables. A limited weighted
variant can multiply each item row by `alpha_i in [0,1]` and use product
costs `alpha_i*F_ri`; it can recover cases where only some item rows are
active. All such cuts need outward coefficient/residual compensation.
Neither an approximate dual nor an LP separation objective is by itself a
certificate. No native implementation or speedup claim is made here.

## Bounded root-LP diagnostic screen

The live strictness control returns compact=0.2, product-McCormick-only=0.2,
and full leader-RLT=1/3. All eleven remaining five-/fifteen-resource models
were then screened in one serial SciPy process, using previously recorded
native guarded feasible upper values for their price caps. Total screen
elapsed was 6.260 seconds. Floating LP objectives below are strength
diagnostics, not certified cut RHSs; native delivery still needs outward
residual repair. No native runtime comparison is claimed.

| Instance | Compact root | Product MC | Leader RLT | Certified radial bound |
|---|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | 17855.595278 | 17856.509220 | 18869.471026 | 23670.896233 |
| OR30x100-0.50_5.dat-50 | 18429.944311 | 18445.022921 | 19646.481634 | 24048.245756 |
| OR30x100-0.50_6.dat-50 | 17625.838294 | 17635.857718 | 18876.248335 | 22991.093323 |
| OR30x100-0.50_7.dat-50 | 18018.544733 | 18018.573510 | 19068.787537 | 23376.249168 |
| OR30x100-0.50_9.dat-50 | 18281.965657 | 18314.067492 | 19503.602475 | 23555.517826 |
| OR10x250-0.50_1.dat-50 | 48009.477884 | 48118.664809 | 55060.252605 | 63939.813370 |
| OR10x250-0.50_2.dat-50 | 46096.089306 | 46193.868935 | 52358.071145 | 61319.466919 |
| OR10x500-0.50_10.dat-50 | 94585.043164 | 94661.193676 | 107161.120138 | 126504.603996 |
| OR10x500-0.50_2.dat-50 | 92861.234247 | 93232.331720 | 105783.709906 | 123009.291069 |
| OR10x500-0.50_8.dat-50 | 93123.419330 | 93418.772440 | 106568.146497 | 122447.752360 |
| OR10x500-0.50_9.dat-50 | 91551.929685 | 91688.641937 | 103870.530812 | 119276.825106 |

Leader-budget RLT is nonredundant and gives much more than the individual
product-McCormick rows. However every full RLT root bound remains below
the cheap certified radial bound. Standalone root RLT therefore has no
current value claim; it may still help within narrower price boxes.
The projected version avoids the large permanent extension but needs its
own bounded separation implementation and measured benefit.

[Reproducible screen](../scripts/prototype_leader_price_rlt.py) and
[complete diagnostics](../results/rlt_price/root_screen.json).
