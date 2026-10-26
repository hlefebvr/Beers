# Resource-core policy floors lifted by resource prices

Research diagnostic only; no native changes or runtime claim. This uses standard
primal/dual weak duality and feasible-policy certificates. No novelty is claimed.
It differs from the previous price-simplex item mixing and leader-price RLT:
those relax each item's competitive product using a feasible upper U. The rows
here use an unconditional reduced-resource policy guarantee, genuine leader
budgets in that guarantee, and no incumbent cutoff.

Let `a=1-x`, `D={0<=a<=1:Wa>=c}`, and let the follower maximize `p'y` subject
to `0<=y<=a`, `Fy<=b`. Let `lambda>=0` be its actual optimal resource duals.
For a subset R of resources, construct any policy `q_R(a)` satisfying

```
0<=q_R(a)<=a,  F_R q_R(a)<=b_R,  p'q_R(a)>=L_R,  for all a in D.
```

The existing radial policy, using normalization over only R, provides such a
policy; the old per-resource exact certificates can be restricted to R. Shared
weighted-policy synthesis on R can raise the guarantee further. This policy
need not satisfy resources outside R. Certify any constants `C_s` bounding
`F_s q_R(a)` above, for s outside R. Then the following row holds at every
bilevel optimum with its optimal KKT duals:

```
p'y + sum_{s outside R} (C_s-b_s)*lambda_s >= L_R.
```

For full bound-aware KKT duals, write stationarity
`p=F'lambda+mu-nu+eta` and strong duality
`p'y=b'lambda+a'mu+u'eta`, with all four dual vectors nonnegative, genuine
lower bound zero, gate dual mu and genuine-upper-bound dual eta. Since
`0<=q_R<=a<=1<=u`, subtraction gives

```
p'y-p'q_R = lambda'(b-Fq_R) + mu'(a-q_R)
            + nu'q_R + eta'(u-q_R)
           >= lambda'(b-Fq_R).
```

Retained-resource terms are nonnegative; the others are at least
`(b_s-C_s)*lambda_s`. This proves the row for **every actual optimal KKT
dual selection**, without choosing canonical multipliers. Infinite genuine
upper bounds have no eta. A tighter built upper bound is allowed only when its
corresponding eta is fixed to zero; otherwise refuse, as in the direct mixing
binder. Mere primal feasibility and stationarity are insufficient: actual
optimality provenance is required. With no active additional bound duals the
usual price expression is `b'lambda+sum_i a_i max(0,p_i-F_i'lambda)`.

A cheap safe fallback is `C_s=sum_i F_si`. A stronger bound needs one small LP
only to select nonnegative multipliers `mu,tau`. For **any** such multipliers,
finite-box residual evaluation certifies

```
C_s = b_R'mu - tau*Llo
      + sum_i max(0,F_si-F_Ri'mu+tau*p_i),
```

where `Llo<=L_R`. This bounds consumption over the larger policy-containing
set `0<=q<=1,F_Rq<=b_R,p'q>=Llo`. Thus neither an LP status nor a numerical
objective is a certificate. The penalty C-b may have either sign. A true
leader upper bound may only enter D when globally valid; node bounds require
node-scoped guarantees or a correctly lifted conditional certificate.

Represent the row with each dual coefficient rounded **up** and RHS rounded
**down**, since all resource duals are nonnegative. Keep represented profit
coefficients exact as stored. A positive tiny dual coefficient cannot be
omitted without a finite valid dual upper bound and RHS compensation. A
negative tiny coefficient may be dropped safely. The target resource-dual
mapping must verify normalized raw row coefficients, stationarity, strong-duality/complementarity provenance and original KKT indices. Existing
`packing_price_mixing_cuts` binding guards are the closest reusable contract.

## Bounded five-case diagnostic

The approved isolated screen used one serial solver thread and 1.298s total
for all five root-end support cores, weighted-policy synthesis and consumption
bounds. All retained lower/upper certificates replay with exact rational
arithmetic and zero LP calls. Source-point resource supports are guidance
only; no model family or filename enters validity. The saved points are old
unstrengthened baseline points, not a benchmark of current radial-root closure.

| Case | Core size | Full-resource weighted floor | Core floor | Increase |
|---|---:|---:|---:|---:|
| OR15 _10 | 4 | 24676.227 | 25025.969 | 349.742 |
| OR15 _5 | 4 | 25302.692 | 25848.891 | 546.199 |
| OR15 _6 | 4 | 24474.335 | 24574.762 | 100.426 |
| OR15 _7 | 5 | 24636.302 | 25377.004 | 740.702 |
| OR15 _9 | 4 | 25227.749 | 25585.295 | 357.546 |

The lifted rows violate these old root-end points by about 6950–7420, but
this is mostly their missing objective floor. It proves firing at those points,
not stronger current root bounds or runtime value. Certified penalty/b ratios
are approximately .46–.59, so a small amount of omitted price can substantially
weaken the floor. All selected profit-aware consumption LPs returned tau=0;
the extra floor constraint did not tighten these consumption bounds. The
candidate's clearest prospective use is deeper nodes whose resource-price
support is reduced by ordinary complementarity branching. A global row can
remain in the existing menu and need not use unsafe local delivery.

**Erratum:** initial informal zero-LP support gains used resource indices from
two different orderings and were discarded before optimization. The observer
uses native/numerical resource order while the standalone parser sorts MPS row
names lexically. This screen matches complete resource coefficient rows and
capacities uniquely, refuses duplicate ambiguity, and records the permutation.
Names alone are insufficient. None of the earlier informal gain numbers should
be cited.

Source: `scripts/prototype_resource_core_price_floor.py`. Evidence:
`results/resource_core_price_floor/screen.json`. Replay:

```
python3 research/lp-lp-cuts/scripts/prototype_resource_core_price_floor.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --replay research/lp-lp-cuts/results/resource_core_price_floor/screen.json
```

The next meaningful test is a bounded matched original-KKT root LP closure
with the current floor installed, separating one support core per round. A
zero objective gain should stop native timing. A later node experiment should
first measure how often price supports shrink to one/two resources and compare
node objective improvement against the existing LP's local bounds, including
preparation time. No such test is included here.

## Prospective native producer

Detect raw packing data internally and bind it once against the current KKT
model, returning the canonical data together with verified resource dual
columns. Specifically resource s maps to
`first_dual_var_idx+Data.follower_row[s]`, never `first_dual_var_idx+s` or a
leader-row index. A caller-reordered Data object must be independently checked
or refused. Verify all raw/current follower resource and gate coefficients,
profits, lower/upper bounds, names, stationarity and complementarity coverage
as the existing price mixing binder does. Original objective offsets do not
enter raw-profit L_R or the row. The target objective may carry an offset, but
probe selection and validity use stored follower profits in the original y
columns.

For a minimal prototype, reuse a single root probe and its support for guidance,
then at most one reduced weighted-policy synthesis and <=k tiny consumption
LPs inside a fixed charged deadline. Cache identical supports. Append the row
only after its coefficient/RHS enclosure and actual represented violation have
passed. Preserve default off and branch policy. Do not reserve existing cut
slots or replace a plain floor; use an explicit incremental allowance and a
matching budget control. A static row can be published to the existing global
menu once verified original KKT dual columns survive its identity mapping.
The menu's existing conic producer assumes original **primal** prefix only, so
it cannot extract these dual rows without a separate certified producer path.
No native implementation is authorized or supplied at this stage.
