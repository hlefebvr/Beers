# Resource-price response chords for canonical packing

Source preparation only. The first implementation is default off, has no
auxiliary LP, and has not been built, run, or measured at this checkpoint.
It does not change automatic density admission. This is disjunctive
convexification of existing KKT implications; no novelty claim is made.

For an item i write S_i=sum_s F_si*lambda_s. Independently certified
ALL-KKT rowwise density caps M_s imply S_i<=sum_s F_si*M_s. Strong
duality and nonnegative upper-bound/gate terms also give
b'lambda<=p'y<=P=sum_i p_i at every follower-optimal KKT selection,
because actual follower lower bounds are zero and genuine availability
is at most one. The profit upper is strengthened without an auxiliary LP:
arbitrary nonnegative represented prices pi independently certify

```
Q(pi)=b'pi+sum_i max(0,p_i-F[:,i]'pi).
```

Starting from P, the implementation tries each single-resource price
pi_r=M_r and the three fixed average vectors pi_s=c*M_s/k with
c in {1/2,1,2} and k the resource count. It retains the smallest valid
upper Q. Dot products F'pi round down before residuals; products, positive
residuals, sums and Q round up. Finite guide values choose certificates;
they are not assumed optimal. The chosen price vector is re-evaluated
independently. Thus b'lambda<=p'y<=Q remains valid for every optimal
follower KKT selection and every availability, without an incumbent.

Any nonnegative represented theta then gives

```
S_i <= U_i(theta) = theta*Q + sum_s M_s*max(0,F_si-theta*b_s).
```

The implementation takes the smaller independently certified upper over
the separate-cap sum and represented breakpoint guides F_si/b_s. It
rounds theta*b_s down before subtracting, residuals/products/sums up,
and evaluates the chosen guide independently again. This is a weak-dual
support certificate, not an LP-solve claim. Neither an incumbent nor a
leader feasibility witness is needed: the unit-box profit P is valid
for every optimal follower KKT selection, not just global bilevel optima.
The original separate-cap upper, chosen theta, resulting aggregate upper,
P, Q and profit-price vector remain in the returned certificate for replay.

For example, p=(3,1), five copies of resource row (1,1), all capacities
3/2, have individual density caps M_s=1. The old separate-cap item upper
is5, while P=4, Q=7/2 and theta=2/3 certify U_i=7/3. The source unit test
requires this strict improvement without making a numerical LP call.

Write U_i for this improved independent upper on S_i.
Nonnegative stationarity contributions and actual lower complementarity
give y_i>0 => S_i<=p_i. Genuine unit gates give 0<=y_i<=1. Therefore

```
S_i + (U_i-p_i)*y_i <= U_i                 when U_i>p_i.
```

At y_i=0 this is the resource-price upper; at positive y_i, S_i<=p_i
and y_i<=1 imply the row. It holds for every optimal follower KKT
selection and every allowed leader availability, including nonoptimal
leaders. Neither a leader row nor an incumbent enters this proof.

The represented implementation encloses U_i upward, encloses
B_i=max(0,U_i-p_i) upward, and independently encloses
R_i=max(U_i,p_i+B_i) upward. It publishes S_i+B_i*y_i<=R_i.
The two branch inequalities are checked independently, avoiding an
assumption that a floating subtraction/addition cancels exactly.
Positive tiny terms can be omitted because all participating variables
are nonnegative. Actual row coefficients/bounds are checked in a staged
model before adoption. A two-second shared preparation allowance covers
binding, rowwise certificates, construction and publication; noninterruptible
copy/adoption time is included in the elapsed report.

The binding is the existing strict raw/built/actual density KKT binding,
including original primal/resource mapping, genuine zero lower bounds,
stationarity, all required complementarity, objective compatibility and
continuous columns. This is stricter than the mathematical theorem needs.
The first implementation always recomputes its own rowwise caps, rather
than trusting named rows or a stale cached tighter-cap vector.

## Relationship to existing cuts

With nu_i the actual lower multiplier and eta_i nonnegative gate terms,
stationarity gives nu_i=S_i+eta_i-p_i. A generic lower-pair hull using
nu_i<=N_i gives only S_i<=p_i+N_i*(1-y_i). Ordinary stationarity FBBT
and eta_i<=p_i can give N_i=U_i, rather than U_i-p_i, because at
zero availability eta_i and nu_i can both be positive. The proposed
response chord eliminates those bound multipliers from its proof.

The native bound-product emitter explicitly returns at the root in
`HighsComplementarityCuts::emitBoundProductCuts`. Its node path uses a
generic pair's global bounds, rather than these stationarity-aware price
chords. Generic intersection cuts might derive some related rows but do
not make this producer a duplicate by construction. The older experimental
`packing_price_mixing_cuts` instead produces incumbent-conditioned summed
objective rows; it is a separate inequality family.

The unit source includes p=(3,1), two resource rows (1,1), both capacities
3/2, so independently certified M=(1,1) and U_low=2. The point
y_low=1/2, S_low=7/4, eta_low=0, nu_low=3/4 satisfies stationarity
and the generic hull y_low+nu_low/2<=1, but violates the new response
row by1/4. It is embedded in actual interleaved KKT rows with reversed
leader partners, and a separate attained KKT point must survive publication.
The theory team's stronger exact SD-envelope witness is recorded separately
in `scripts/check_or810_mixed_price_witness.py`.

## Possible later strengthening

For any resource subset R with U_iR=sum_{s in R}F_si*M_s>p_i,

```
sum_{s in R} F_si*lambda_s + (U_iR-p_i)*y_i <= U_iR.
```

The full disjunctive hull of y_i=0 with the resource-price box versus
0<=y_i<=1 with S_i<=p_i is

```
sum_s F_si*max(0,lambda_s-(1-y_i)*M_s) <= p_i*y_i.
```

At a known LP point the strongest subset is obtained by retaining
lambda_s>(1-y_i)*M_s. This takes linear work in the resource count,
without enumerating all subsets. A reliable original-space point after
SD delivery and a separate bounded separation plan are prerequisites for
that extension. The current source prepares only the static full-resource
row, at most one per item. No subset separation or native-tree hook is
implemented or measured here.
