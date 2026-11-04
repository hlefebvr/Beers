# Mixed resource-price and follower-activity inequalities

These are elementary disjunctive convexification cuts specialized to verified
packing KKT structure, with no mathematical novelty claim. They can add linear
content beyond the component price boxes, individual complementarity hulls,
and the specified full native strong-duality extended formulation. An exact
small witness below establishes that limited algebraic statement; actual
native root progress and performance remain unmeasured.

For `max p'y: Fy<=b,0<=y<=a<=1`, let Ms be certified ALL-KKT resource-price
bounds. At any positive y_i, actual lower-bound complementarity gives nu_i=0.
Stationarity and nonnegative gate/upper dual contributions imply

```
S_i=sum_s F_si*lambda_s <= p_i.
```

At y_i=0, the price boxes give `S_i<=U_i=sum_s F_si*Ms`. Hence the valid chord
for every follower-optimal KKT representation and every unit availability is

```
S_i + max(0,U_i-p_i)*y_i <= U_i.
```

If U_i<=p_i this is just the existing box consequence S_i<=U_i. Otherwise it
is the convex hull of the scalar disjunction `y_i=0 OR S_i<=p_i` over
`0<=y_i<=1,0<=S_i<=U_i`. No leader row, objective alignment, incumbent or
leader-optimality premise enters validity. Local resource or y upper bounds
can strengthen the row, but then its validity is local unless recertified.
Positive actual follower lower bounds, free/negative stationarity terms or
missing complementarity require a new proof or refusal.

For comparison, stationarity `S_i+eta_i-nu_i=p_i` and the ordinary lower-pair
hull `nu_i<=N_i*(1-y_i)` imply only
`S_i<=p_i+N_i*(1-y_i)`, together with S_i<=U_i. The chord is strictly stronger
at fractional points when `N_i>U_i-p_i>0`. Even gate caps eta_i<=p_i and
ordinary stationarity bound propagation generally give N_i<=U_i, not
U_i-p_i: simultaneous positive gate/lower duals remain possible in the boxed
linear relaxation. Existing more powerful disjunctive separation could derive
the chord; source-name absence alone does not establish nonimplication.

The same argument applies to any nonnegative price direction d. Let
`U=sum_s d_s*Ms` and

```
h_i=max{d'lambda:0<=lambda<=M,F[:,i]'lambda<=p_i}.
```

A bounded fractional-knapsack support computes h_i without an LP. Then
`d'lambda+(U-h_i)*y_i<=U` is valid. Subset directions give stronger facets
than the single full sum in some regions. This is a formulation option,
not an instruction to add all subsets or a performance claim.

## Exact nonimplication witness

Follower profits are (3,2,1), with resource `y0+y1+y2<=3/2`, unit gates and
zero actual lower bounds. The exact rowwise density price cap is lambda<=2:
the only item strictly above density2 has possible load1<3/2. The leader
minimizes the same follower profit under `x0+x1+x2<=1/4` and unit boxes.

Consider the following point in the stated boxed KKT relaxation:

| Quantity | Exact value |
|---|---|
| x | (1/4,0,0) |
| y | (3/4,1/4,1/2) |
| resource lambda | 2 |
| gate eta | (1,0,0) |
| lower nu | (0,0,1) |
| SD product-envelope z | (3/4,0,0) |
| gate upper bounds | (3,2,1) |
| lower-dual upper bounds | (2,2,2) |

Its objective is13/4. The exact checker verifies genuine leader feasibility,
primal resource/gate boxes, stationarity, price bounds and every individual
resource/gate/lower complementarity hull. It also checks both ordinary
McCormick sides for z_i=x_i*eta_i and the complementarity-substituted sides
for z_i=(1-y_i)*eta_i. In particular the four native upper facet families are

```
z_i<=eta_i, z_i<=p_i*x_i, z_i<=eta_i, z_i<=p_i*(1-y_i).
```

The full linear SD equation holds with equality:

```
p'y - b*lambda - sum(eta) + sum(z) = 0.
```

Every one of the64 choices of the four native per-item OE1/OE2/C1/C2 upper
facets gives a satisfied corner aggregate. Thus the point lifts to the entire
specified native SD EF, not merely one projected row. Nevertheless the new
low-profit-item row is `lambda+y2<=2`, with activity5/2 and violation1/2.

The true bilevel optimum is15/4. Indeed the leader budget leaves a0>=3/4,
a1>=3/4 and a0+a1>=7/4. The follower can fill a0 from profit3 and
`3/2-a0=1/2+x0<=3/4` from profit2, so its optimum is4-x0>=15/4. A genuine
KKT optimum has the same x and resource/gate/lower duals as above, but
`y=(3/4,3/4,0)` and actual SD products `(1/4,0,0)`. It satisfies the mixed
row. Another exact cube-wide KKT point `a=(0,1/2,1),y=a,lambda=1` has
`y2=1` and attains the mixed row at equality; its leader violates the small
budget, which is permitted for this separate all-availability proof control.

This is a raw-box algebraic nonimplication statement. It is not an untouched
facade/current presolved-root capture, and includes no critical-price global
objective floor. The already implemented scalar critical-price method would
solve this one-resource example exactly; the witness explains content that
could matter when several-resource global objective floors remain incomplete.
It does not prove a native root-bound or runtime gain on OR810.

The tiny [checker](../scripts/check_or810_mixed_price_witness.py) and
[exact result](../results/or810_mixed_price_witness.json) use Fraction only:

```
python3 research/lp-lp-cuts/scripts/check_or810_mixed_price_witness.py
```

No LP, native solver, official instance scan or build is invoked. An initial
checker attempt passed Fraction objects to a JSON-hashing helper and failed;
converting synthetic input values to exact strings fixes serialization only.
All displayed checks then pass.

## Prior literature and interpretation

Yu, Mitchell and Pang's
[LPCC branch-and-cut paper](https://arxiv.org/pdf/1802.02941) develops valid
constraints exploiting complementarity directly and a dedicated global
algorithm. Kleinert, Labbe, Plein and Schmidt's
[primal-dual inequality paper](https://optimization-online.org/wp-content/uploads/2020/06/7826.pdf)
derives strong-duality cuts and McCormick strengthenings for linear bilevel
optimization. The present chord is a standard convexification of a
complementarity-implied disjunction, using independently certified packing
resource-price caps. This scoped literature check makes no novelty or
priority claim. The possible contribution is an inexpensive structurally
verified implementation with measured value on unresolved OR cases.
