# Joint leader-budget and competitive-price-simplex RLT

Status: formulation, analytic strictness proof and standalone certificate
prototype; no optimization screen or native runtime claim. This is standard
RLT/perspective machinery, not a claim of a new general principle. It differs
from the already measured negative in `leader_price_rlt.md` by coupling each
item's products across **all** resource prices through the new competitive
price simplex. The earlier prototype has no such coupling rows.

For the detected unit-gate packing interdiction class, use availability
`a=1-x in D={0<=a<=1:Wa>=c}`, `c=W1-A`, and resource prices `lambda>=0`.
The exact auxiliary objective is

```
b'lambda+sum_i z_i,
z_i=a_i*max(0,p_i-F_i'lambda).
```

A guarded valid continuous-leader upper bound U permits restriction to
`b'lambda<=U`. Outside this simplex the true objective already exceedsU.
A restricted certified lower L becomes the global bound min(U,L). An upper
value valid only for a continuous leader relaxation must not be installed as
an integer-leader incumbent/cutoff; the usual relaxation-domain distinction
still applies.

## Extended valid relaxation

Introduce `v_is=a_i*lambda_s`. For any covered price box `[l,u]`, keep all
four McCormick bounds:

```
v_is>=l_s*a_i,
v_is>=lambda_s-u_s*(1-a_i),
v_is<=u_s*a_i,
v_is<=lambda_s-l_s*(1-a_i).
```

Keep the compact projected item planes and finite `0<=z_i<=p_i`, and add

```
z_i>=p_i*a_i-sum_s F_si*v_is.
```

Two genuine leader-budget product inequalities, for every j,s, are

```
sum_i W_ji*(v_is-l_s*a_i)>=c_j*(lambda_s-l_s),
sum_i W_ji*(u_s*a_i-v_is)>=c_j*(u_s-lambda_s).
```

The **additional price-simplex RLT** rows, for every item i, are

```
sum_s b_s*v_is<=U*a_i,
sum_s b_s*(lambda_s-v_is)<=U*(1-a_i).
```

They follow by multiplying `U-b'lambda>=0` by `a_i` and `1-a_i`.
A genuine nonlinear price point lifts with `v_is=a_i lambda_s`, proving
that none of these rows removes a true competitive auxiliary solution.
All data remain in a bounded LP, so exact/outward finite-box multiplier
residual repair certifies a lower bound without trusting its reported
objective, feasibility, or dual feasibility. The global price-domain cover
and interruption safeguards remain required for spatial use.

For OR15 (n100,k15,15leader budgets), this extension has1715 columns. At the
zero-lower-price root it needs approximately4500 nontrivial McCormick rows,
450leader RLT rows,200price RLT rows,100lifted item rows and216compact/common
rows. It could be more expensive than its bound gain warrants. New main-KKT
auxiliary columns would also affect heuristic completion/layout contracts;
a standalone global auxiliary objective certificate is the safer first route.

## Dominance over all per-item mixing planes

For every tau>=0, a lifted feasible point has

```
sum_s F_si*v_is
 <=sum_s (F_si-b_s*tau)_+*lambda_s
   +tau*sum_s b_s*v_is
 <=sum_s (F_si-b_s*tau)_+*lambda_s+tau*U*a_i.
```

Use `0<=v_is<=lambda_s` for the first inequality and the first price RLT row
for the second. Combining with the lifted item row proves every projected
mixing inequality

```
z_i>=(p_i-U*tau)*a_i-sum_s(F_si-b_s*tau)_+*lambda_s.
```

Thus the extended price-RLT relaxation dominates the full per-item mixing
family, before any leader RLT is added. At a zero-lower root box with caps
`u_s=U/b_s`, their projections are in fact equivalent when item blocks have
no leader-product coupling. Maximizing `F_i'v_i` over
`0<=v_i<=lambda,b'v_i<=U*a_i` gives the same mixing family by continuous
knapsack LP duality. Since F>=0, a maximizing vector can be chosen with
`b'v_i=min(b'lambda,U*a_i)`; then the complementary price RLT row also holds
because `b'lambda<=U`. These two budget rows imply the coordinate McCormick
bounds at those caps. Leader RLT couples the item blocks and can strictly
strengthen this projection. On narrower general boxes, dominance remains
valid; do not assume the same simple equivalence statement.

## Strict combination on positive nonredundant resources

Use two items with profits `(1,1)`, leader budget `x0+x1<=3/2`, resources

```
(19/25)y0+(37/50)y1<=1/2,
(37/50)y0+(19/25)y1<=1/2,
0<=y<=a=1-x.
```

Both resources are nonredundant: the point `(25/37,0)` satisfies the resource
with coefficient37/50 at equality and violates the one with coefficient19/25;
reverse the coordinates for the other witness. The true bilevel optimum is
1/2. Availability has sum>=1/2, so a follower vector of total1/2 fits below a;
each coefficient is at most19/25<1, so both resources accept it. A leader
leaving availability `(1/2,0)` attains that value. Consequently U=1/2 and
price caps `[0,1]^2` are valid.

The complete per-item mixing relaxation admits the symmetric point

```
a_i=1/4, lambda_s=1/8, z_i=1/16,
objective=1/4.
```

It suffices to check tau0,37/25,38/25: the candidate RHSs are1/16,1/16,3/50,
respectively. The old leader-only RLT relaxation admits

```
a_i=1/2, lambda_s=1/3, v_is=1/3 for all i,s, z_i=0,
objective=1/3.
```

Both sets of rows from the earlier measured prototype hold, as do the
competitive simplex and projected compact rows.

The **combined** relaxation has objective at least49/125=.392. Replace all
resource entries by their upper bound f=19/25 to weaken its lifted item rows.
The resulting model is invariant under independent item/resource permutations,
so average any optimum to obtain `a_i=s,lambda_s=t,v_is=w,z_i=r`. Its constraints
include

```
w<=t,
2*w<=s,                         (new price RLT)
w<=s-1/4+t/4,                   (leader RLT)
r>=s-2*f*w.
```

Put `alpha=4f/5`, `beta=16f/5-2`, `gamma=4-16f/5`, all nonnegative here.
Their combination of `t-w>=0`, `s-2w>=0`, and
`s+t/4-w>=1/4` gives

```
t+2s-4f*w>=gamma/4=1-4f/5=49/125.
```

Since `t+2r>=t+2s-4f*w`, this lower bound follows. A full combined feasible
point `a_i=2/5,lambda_s=1/5,v_is=1/5,z_i=1/10` has objective2/5. Therefore

```
per-item mixing bound <=1/4,
old leader RLT bound <=1/3,
combined bound in [49/125,2/5],
true optimum=1/2.
```

This proves a strict gain over both previously tested relaxations on one
positive, nonredundant two-resource example. It establishes no OR15 gain or
native speedup. Exact source-only rational checks verify all displayed
feasible points and the nonnegative lower-bound combination, with zero LPs.

## Standalone screen and replay

`prototype_joint_price_rlt.py` compares compact, all per-item mixing,
leader RLT, price RLT, and combined RLT. It uses exact rational competitive
caps U/b for certificate construction (floating model coefficients select
multipliers only). All variants receive the same guarded U and simplex.
The default screen includes the analytical control before the listed models.
An explicit no-optimization check is

```
python3 research/lp-lp-cuts/scripts/prototype_joint_price_rlt.py --source-controls
```

Only in an explicitly coordinated idle interval, run

```
python3 research/lp-lp-cuts/scripts/prototype_joint_price_rlt.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --instances-file ACTUAL_FIVE_CASE_MEMBERSHIP_FILE \
 --previous-audit research/lp-lp-cuts/results/vector_price_primal/timing/analysis.json \
 --output /tmp/or15-joint-price-rlt.json --seconds 90 --lp-seconds 8
python3 research/lp-lp-cuts/scripts/prototype_joint_price_rlt.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --replay /tmp/or15-joint-price-rlt.json
```

`--controls-only` runs actual tiny LPs and still requires an idle machine.
`--variants` can reduce the screen to mixing/leader-rlt/combined-rlt if time
is tight. `--upper-json` alternatively accepts a mapping of model to guarded
upper value. The existing audit schema/path has been verified previously;
its guarded incumbent proof is inherited and explicitly not recertified by
this script. Every successful LP stores rounded nonnegative multipliers,
its exact restricted LP lower bound, and min(U,L). Replay reconstructs rows,
checks input hashes and exact finite-box residual bounds, and runs no LPs.

A combined OR15 root bound below the existing cheap radial floor would not
justify an extra native root row. It could still justify a bounded stronger
price-box search if narrower-box certificates improve enough to offset the
larger LP cost. Such a search and full native timings would be separate work.

Native-audit decimal upper values are round-trip-double headers. The screen
restores that binary value and moves one representable value upward before
exact arithmetic; explicit rational upper-JSON inputs retain their stated
certificate value. Underlying upper-witness provenance remains inherited,
not independently revalidated by this screen.
